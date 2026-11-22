#!/usr/bin/env Rscript
# Fixed-effect plasma exposure and forward summary-data MR.

plasma_sources <- c("ukb", "decode", "fenland", "aricea", "interval")
ad_outcomes <- c("AD_Kunkle", "AD_FinnGen")

columns <- function(x, required) {
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}

read_table <- function(file) read.csv(file, stringsAsFactors = FALSE, check.names = FALSE,
                                     fileEncoding = "UTF-8-BOM")

write_table <- function(x, file) {
  # OUTPUT CLASSIFICATION: SAFE TO DOWNLOAD (aggregate summary estimates).
  write.csv(x, file, row.names = FALSE, na = "")
}

exposure_effects <- function(file) {
  d <- read_table(file)
  beta_cols <- paste0("beta_", plasma_sources)
  se_cols <- paste0("se_", plasma_sources)
  columns(d, c("rsid", "pos_grch38", "ea", "oa", "maf", beta_cols, se_cols))
  b <- as.matrix(d[beta_cols])
  se <- as.matrix(d[se_cols])
  eligible <- rowSums(is.finite(b) & is.finite(se) & se > 0) == length(plasma_sources)
  keep <- eligible & d$pos_grch38 >= 148903318 & d$pos_grch38 <= 150918572 &
    grepl("^rs[0-9]+$", d$rsid) & d$ea %in% c("A", "C", "G", "T") &
    d$oa %in% c("A", "C", "G", "T") & d$ea != d$oa &
    !paste0(d$ea, d$oa) %in% c("AT", "TA", "CG", "GC")
  keep[is.na(keep)] <- FALSE
  d <- d[keep, ]
  weights <- 1 / se[keep, , drop = FALSE]^2
  d$beta_fe <- rowSums(b[keep, , drop = FALSE] * weights) / rowSums(weights)
  d$se_fe <- 1 / sqrt(rowSums(weights))
  d$f_fe <- (d$beta_fe / d$se_fe)^2
  d$p_fe <- 2 * pnorm(-sqrt(d$f_fe))
  d
}

select_instruments <- function(args) {
  d <- exposure_effects(args[1])
  candidates <- subset(d, p_fe < 5e-8 & maf >= .01 & maf <= .5 & f_fe >= 10)
  if (!nrow(candidates) || anyDuplicated(candidates$rsid))
    stop("Expected unique candidate rsIDs passing the five-source selection.")
  association <- tempfile(fileext = ".tsv")
  prefix <- tempfile()
  on.exit(unlink(c(association, Sys.glob(paste0(prefix, ".*")))))
  # OUTPUT CLASSIFICATION: SAFE TO DOWNLOAD (public reference and exposure summary input).
  write.table(data.frame(ID = candidates$rsid, A1 = candidates$ea,
                         P = sprintf("%.6g", candidates$p_fe)),
              association, sep = "\t", quote = FALSE, row.names = FALSE)
  options <- c("--pfile", shQuote(args[4]), "--keep", shQuote(args[5]))
  if (length(args) == 6) options <- c(options, "--psam", shQuote(args[6]))
  # OUTPUT CLASSIFICATION: SAFE TO DOWNLOAD (public EUR reference clump results).
  status <- system2(args[3], c(options, "--clump", shQuote(association), "--clump-id-field", "ID",
                  "--clump-a1-field", "A1", "--clump-p-field", "P", "--clump-p1", "5e-8",
                  "--clump-r2", "0.1", "--clump-kb", "10000", "--clump-unphased", "--out", shQuote(prefix)))
  if (status != 0 || !file.exists(paste0(prefix, ".clumps"))) stop("PLINK clumping failed.")
  clumps <- read.table(paste0(prefix, ".clumps"), header = TRUE, comment.char = "", check.names = FALSE)
  d <- candidates[match(clumps$ID, candidates$rsid), ]
  stopifnot(nrow(d) > 0, !anyNA(d$rsid))
  write_table(d[order(d$p_fe), c("rsid", "pos_grch38", "ea", "oa", "maf", "beta_fe", "se_fe", "p_fe", "f_fe")], args[2])
}

harmonize <- function(args) {
  exposures <- exposure_effects(args[1])
  instruments <- read_table(args[2])$rsid
  y <- read_table(args[3])
  columns(y, c("outcome", "rsid", "pos_grch38", "ea", "oa", "beta", "se"))
  if (!length(instruments) || anyDuplicated(instruments)) stop("Supply one row per original instrument.")
  proxies <- if (length(args) == 5) read_table(args[5]) else data.frame(outcome=character(), requested=character(), rsid=character())
  columns(proxies, c("outcome", "requested", "rsid"))
  if (anyDuplicated(proxies[c("outcome","requested")])) stop("Supply one eligible proxy per missing instrument and outcome.")
  all_rows <- list()
  for (outcome in unique(y$outcome)) {
    endpoint <- y[y$outcome == outcome, ]
    endpoint <- endpoint[is.finite(endpoint$beta) & is.finite(endpoint$se) & endpoint$se > 0, ]
    used <- character()
    for (requested in instruments) {
      replacement <- proxies$rsid[proxies$outcome == outcome & proxies$requested == requested]
      for (id in unique(c(requested, replacement))) {
        x <- exposures[exposures$rsid == id, ]
        o <- endpoint[endpoint$rsid == id, ]
        if (!nrow(x) || !nrow(o)) next
        m <- merge(x, o, by = c("rsid", "pos_grch38"), suffixes = c(".x", ".y"))
        same <- m$ea.x == m$ea.y & m$oa.x == m$oa.y
        swap <- m$ea.x == m$oa.y & m$oa.x == m$ea.y
        m <- m[which(same | swap), ]
        if (!nrow(m)) next
        if (nrow(m) != 1 || id %in% used) stop("Nonunique aligned variant: ", outcome, " / ", id)
        if (id != requested && !(is.finite(m$maf) && m$maf >= .01 && m$p_fe < 5e-8 && m$f_fe >= 10))
          stop("Proxy fails exposure eligibility: ", id)
        used <- c(used, id)
        sources <- c("fe", plasma_sources)
        all_rows[[length(all_rows)+1]] <- data.frame(
          outcome=outcome, requested=requested, rsid=id, ea=m$ea.x, oa=m$oa.x, source=sources,
          bx=unlist(m[paste0("beta_", sources)], use.names=FALSE),
          sx=unlist(m[paste0("se_", sources)], use.names=FALSE),
          by=if (m$ea.x == m$ea.y) m$beta else -m$beta, sy=m$se)
        break
      }
    }
  }
  if (!length(all_rows)) stop("No harmonizable outcome variants.")
  write_table(do.call(rbind, all_rows), args[4])
}

ivw <- function(bx, by, covariance) {
  information <- drop(crossprod(bx, solve(covariance, bx)))
  if (!is.finite(information) || information <= 0) stop("Zero or invalid instrument information.")
  beta <- drop(crossprod(bx, solve(covariance, by))) / information
  residual <- by - beta * bx
  c(beta = beta, se = 1 / sqrt(information), Q = drop(crossprod(residual, solve(covariance, residual))))
}

ar_interval <- function(d) {
  # Invert the joint normal test with exposure and outcome associations estimated independently.
  k <- nrow(d)
  critical <- qchisq(.95, k)
  score <- function(theta) sum((d$by - theta*d$bx)^2 / (d$sy^2 + theta^2*d$sx^2)) - critical
  mesh <- 10^seq(-3, 5, length.out=1500)
  grid <- c(-rev(mesh), 0, mesh)
  values <- vapply(grid, score, numeric(1))
  limit <- sum((d$bx / d$sx)^2) - critical
  if (any(sign(values[c(1, length(values))]) != sign(limit))) stop("Enlarge AR inversion range.")
  cross <- which(head(values, -1) * tail(values, -1) < 0)
  roots <- vapply(cross, function(i) uniroot(score, grid[c(i,i+1)], tol=1e-12)$root, numeric(1))
  bounds <- c(-Inf, sort(unique(c(roots, grid[values==0]))), Inf)
  intervals <- character()
  for (i in seq_len(length(bounds)-1)) {
    pair <- bounds[c(i, i+1)]
    inside <- if (any(is.infinite(pair))) limit <= 0 else score(mean(pair)) <= 0
    if (inside) intervals <- c(intervals, sprintf("[%s, %s]", format(pair[1],digits=9),format(pair[2],digits=9)))
  }
  list(p=pchisq(score(0) + critical, k, lower.tail=FALSE), set=if (length(intervals)) paste(intervals, collapse="; ") else "empty")
}

fit_groups <- function(args) {
  d <- read_table(args[1])
  columns(d, c("outcome","rsid","source","bx","sx","by","sy"))
  if (!"requested" %in% names(d)) d$requested <- d$rsid
  if (any(!is.finite(as.matrix(d[c("bx","by","sx","sy")]))) || any(d$sy <= 0 | d$sx <= 0) ||
      anyDuplicated(d[c("outcome","source","rsid")]) || anyDuplicated(d[c("outcome","source","requested")]) ||
      anyNA(d[c("outcome","source","rsid","requested")]) || !nrow(d)) stop("Invalid or duplicated MR inputs.")
  rows <- list()
  record <- function(source, outcome, method, x, k, omitted="", ar=NULL) {
    rows[[length(rows)+1]] <<- data.frame(source=source,outcome=outcome,method=method,omitted=omitted,
       k=k,beta=unname(x["beta"]),se=unname(x["se"]),Q=unname(x["Q"]),
       p_AR=if (is.null(ar)) NA_real_ else ar$p, CI_AR_logOR=if (is.null(ar)) "" else ar$set)
  }
  for (g in split(d, interaction(d$outcome,d$source,drop=TRUE))) {
    src <- g$source[1]; outcome <- g$outcome[1]; k <- nrow(g)
    fit <- function(i, r=diag(length(i))) ivw(g$bx[i], g$by[i], r * outer(g$sy[i],g$sy[i]))
    idx <- seq_len(k); estimate <- fit(idx)
    record(src,outcome,"fixed IVW",estimate,k,ar=ar_interval(g))
    if (src != "fe") next
    if (k>1) {
      over <- estimate
      over["se"] <- estimate["se"]*sqrt(max(1, estimate["Q"]/(k-1)))
      record(src,outcome,"multiplicative IVW",over,k)
      for (i in idx) record(src,outcome,"leave one out",fit(idx[-i]),k-1,g$requested[i])
    }
    lead <- which(g$rsid=="rs45548131")
    if (length(lead)) {
      record(src,outcome,"lead Wald",fit(lead),1,ar=ar_interval(g[lead, , drop=FALSE]))
      delta <- fit(lead)
      delta["se"] <- sqrt((g$sy[lead]/g$bx[lead])^2 + (g$by[lead]*g$sx[lead]/g$bx[lead]^2)^2)
      record(src,outcome,"lead delta",delta,1)
    }
    if (length(args) == 3) {
      path <- file.path(args[3],paste0(outcome,".csv"))
      if (!file.exists(path)) stop("Missing signed LD matrix: ",path)
      ld <- as.matrix(read.csv(path,row.names=1,check.names=FALSE))
      stopifnot(!anyDuplicated(colnames(ld)),all(g$rsid %in% rownames(ld)),all(g$rsid %in% colnames(ld)))
      ld <- ld[g$rsid,g$rsid,drop=FALSE]
      stopifnot(all(is.finite(ld)),isSymmetric(ld,tol=1e-8),all(abs(diag(ld)-1)<1e-8))
      chol(ld)
      record(src,outcome,"LD-adjusted IVW",fit(idx,ld),k)
      take <- integer()
      for (j in order((g$bx/g$sx)^2,decreasing=TRUE)) {
        if (all(ld[j,take]^2 < .001)) take <- c(take,j)
      }
      record(src,outcome,"retained set r2 < .001",fit(take),length(take))
    }
  }
  estimates <- do.call(rbind, rows)
  discovery <- estimates[estimates$outcome %in% ad_outcomes, ]
  if (nrow(discovery)) {
    sets <- split(discovery,interaction(discovery$source,discovery$method,discovery$omitted,drop=TRUE))
    for (g in sets) {
      if (!setequal(ad_outcomes, g$outcome)) next
      pooled <- ivw(rep(1,2),g$beta,diag(g$se^2,2))
      record(g$source[1],"AD_meta",g$method[1],pooled,NA_integer_,g$omitted[1])
    }
  }
  result <- do.call(rbind,rows)
  result$OR <- exp(result$beta)
  result$lower <- exp(result$beta - 1.96*result$se)
  result$upper <- exp(result$beta + 1.96*result$se)
  result$P <- 2 * pnorm(-abs(result$beta/result$se))
  df <- ifelse(result$outcome=="AD_meta",1,result$k-1)
  result$Q_P <- NA_real_
  result$Q_P[df>0] <- pchisq(result$Q[df>0],df[df>0],lower.tail=FALSE)
  family <- c("DLB","FTD","PD","ALS","MS","Migraine")
  include <- result$source=="fe" & result$method=="fixed IVW" & result$outcome %in% family
  result$P_BH <- NA_real_
  if (sum(include)==length(family)) result$P_BH[include] <- p.adjust(result$P[include],"BH")
  write_table(result,args[2])
}

args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; params <- args[-1]
if (identical(mode,"select") && length(params) %in% 5:6) {
  select_instruments(params)
} else if (identical(mode,"harmonize") && length(params) %in% 4:5) {
  harmonize(params)
} else if (identical(mode,"fit") && length(params) %in% 2:3) {
  fit_groups(params)
} else {
  stop(paste("Select: external_mr.R select exposure.csv instruments.csv plink2 EUR_pfile EUR.keep [panel.psam]",
             "Align:  external_mr.R harmonize exposure.csv instruments.csv outcomes.csv harmonized.csv [proxies.csv]",
             "Fit:    external_mr.R fit harmonized.csv estimates.csv [signed_LD_directory]",sep="\n"))
}

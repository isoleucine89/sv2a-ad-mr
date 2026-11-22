# Approximate Bayes factor colocalization in the SV2A region.
# Rscript colocalization.R exposure.csv outcome.csv cc posteriors.csv [match] [p] [variance_factor]
# Both CSVs contain chr, pos, ea, oa, beta, se on the forward strand of GRCh38.
# beta is on the ea dosage scale. For AD use log odds and cc; for a QTL use quant.
# match = alleles, rsid, or ref_alt. The last two need extra columns rsid or ref,alt.
# p = marginal association prior for both traits. Use 1e-4 for the main comparison.
# variance_factor multiplies exposure variance; use 1 for the main comparison.

regional_variants <- function(x, match_by) {
  required <- c("chr", "pos", "ea", "oa", "beta", "se",
                switch(match_by, rsid = "rsid", ref_alt = c("ref", "alt")))
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  x$chr <- sub("^chr", "", x$chr)
  bases <- c("A", "C", "G", "T")
  x$ea <- toupper(x$ea)
  x$oa <- toupper(x$oa)
  x <- x[which(x$chr == "1" & x$pos >= 148903318 & x$pos <= 150918572 &
               is.finite(x$beta) & is.finite(x$se) & x$se > 0 &
               x$ea %in% bases & x$oa %in% bases & x$ea != x$oa), ]
  pair <- paste0(pmin(x$ea, x$oa), pmax(x$ea, x$oa))
  keep <- !pair %in% c("AT", "CG")
  id <- paste(x$chr, x$pos, pair, sep = ":")
  if (match_by == "rsid") {
    keep <- keep & !is.na(x$rsid) & nzchar(x$rsid)
    id <- paste(id, x$rsid, sep = ":")
  }
  if (match_by == "ref_alt") {
    ref <- toupper(x$ref)
    alt <- toupper(x$alt)
    keep <- keep & ((ref == x$ea & alt == x$oa) | (ref == x$oa & alt == x$ea))
    id <- paste(id, ref, alt, sep = ":")
  }
  v <- data.frame(id, ea = x$ea, beta = x$beta, se = x$se)[which(keep), ]
  # Ambiguous duplicate records cannot contribute two independent variants.
  v[!duplicated(v$id) & !duplicated(v$id, fromLast = TRUE), ]
}

# GLGC release P columns for non-palindromic SNVs in GRCh37 chr1:148–152 Mb,
# prior to liftover and matching to AD. Estimate the factor separately per lipid.
glgc_variance_factor <- function(p, p_gc) {
  use <- is.finite(p) & p > 1e-8 & p < 0.3 &
         is.finite(p_gc) & p_gc > 0 & p_gc < 0.99
  if (!any(use)) stop("No usable pairs of GLGC P values")
  median((qnorm(p[use] / 2) / qnorm(p_gc[use] / 2))^2)
}

regional_coloc <- function(exposure, outcome, type, match_by = "alleles",
                           marginal_prior = 1e-4, variance_factor = 1) {
  type <- match.arg(type, c("cc", "quant"))
  match_by <- match.arg(match_by, c("alleles", "rsid", "ref_alt"))
  stopifnot(marginal_prior %in% c(1e-4, 1e-5), is.finite(variance_factor), variance_factor > 0)
  x <- regional_variants(exposure, match_by)
  y <- regional_variants(outcome, match_by)
  d <- merge(x, y, by = "id", suffixes = c("_x", "_y"))
  if (nrow(d) < 2) stop("Fewer than two shared variants passed harmonization")
  # Quantitative traits use within-source standardized effects.
  d1 <- list(snp = d$id, beta = d$beta_x, varbeta = variance_factor * d$se_x^2,
             type = "quant", sdY = 1)
  d2 <- list(snp = d$id, beta = ifelse(d$ea_x == d$ea_y, d$beta_y, -d$beta_y),
             varbeta = d$se_y^2, type = type)
  if (type == "quant") d2$sdY <- 1

  shared_priors <- marginal_prior * c(0.01, 0.1, 0.5, 1)
  rows <- lapply(shared_priors, function(p12) {
    result <- coloc::coloc.abf(d1, d2, p1 = marginal_prior, p2 = marginal_prior, p12 = p12)
    posterior <- result$summary[paste0("PP.H", 0:4, ".abf")]
    names(posterior) <- paste0("PP.H", 0:4)
    data.frame(n = nrow(d), p1 = marginal_prior, p2 = marginal_prior, p12 = p12,
               as.list(posterior), row.names = NULL)
  })
  do.call(rbind, rows)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 4:7)
    stop("Usage: Rscript colocalization.R exposure.csv outcome.csv cc|quant output.csv [alleles|rsid|ref_alt] [1e-4|1e-5] [variance_factor]")
  match_by <- if (length(args) >= 5) args[5] else "alleles"
  p <- if (length(args) >= 6) as.numeric(args[6]) else 1e-4
  factor <- if (length(args) == 7) as.numeric(args[7]) else 1
  out <- regional_coloc(read.csv(args[1]), read.csv(args[2]), args[3], match_by, p, factor)
  # OUTPUT CLASSIFICATION: SAFE TO DOWNLOAD (aggregate posterior probabilities)
  write.csv(out, args[4], row.names = FALSE)
}


# Secondary analyses using harmonized summary statistics.
# Rscript secondary.R reverse kunkle.csv finngen.csv
# Rscript secondary.R phenome finngen_phenotypes.csv opentargets_membership.csv

reverse_mr <- function(path, cohort) {
  d <- read.csv(path)
  required <- c("rsid", "ad_beta", "ad_se", "sv2a_beta", "sv2a_se")
  stopifnot(all(required %in% names(d)), !anyDuplicated(d$rsid), nrow(d) > 1L,
            all(is.finite(as.matrix(d[required[-1]]))), all(d$ad_se > 0 & d$sv2a_se > 0))
  # Both effects use the same allele. The outcome is a source-standardized protein.
  w <- 1 / d$sv2a_se^2
  information <- sum(w * d$ad_beta^2)
  stopifnot(information > 0)
  beta <- sum(w * d$ad_beta * d$sv2a_beta) / information
  q <- sum(w * (d$sv2a_beta - beta * d$ad_beta)^2)
  df <- nrow(d) - 1L
  q_p <- pchisq(q, df, lower.tail = FALSE)
  dispersion <- if (q_p < 0.05) max(1, q / df) else 1
  se <- sqrt(dispersion / information)
  data.frame(cohort, k = nrow(d), beta, se, p = 2 * pnorm(-abs(beta / se)),
             q, df, q_p, dispersion)
}

phenome <- function(endpoints, membership) {
  d <- read.csv(endpoints)
  m <- read.csv(membership)
  stopifnot(all(c("endpoint", "rsid", "p") %in% names(d)), !anyDuplicated(d$endpoint),
            all(d$rsid == "rs45548131"), nrow(d) == 2754L,
            all(is.finite(d$p) & d$p >= 0 & d$p <= 1))
  stopifnot(all(c("study_locus_id", "study_type", "category", "target_gene") %in% names(m)),
            !anyNA(m$study_locus_id), !anyDuplicated(m$study_locus_id))
  if ("query_rsid" %in% names(m)) stopifnot(all(m$query_rsid == "rs45548131"))
  hit <- which(d$p < 0.05 / nrow(d))
  cat("FinnGen R13: endpoint-wise Bonferroni results\n")
  print(d[hit[order(d$p[hit])], c("endpoint", "p")], row.names = FALSE)
  cat("Endpoints with P < 5e-8:", sum(d$p < 5e-8), "\n")
  cat("\nOpen Targets: numbers of credible sets containing the queried variant\n")
  print(with(m, table(study_type, category)))
  molecular <- m[m$study_type != "gwas", , drop = FALSE]
  cat("\nMolecular QTL records by target gene\n")
  print(sort(table(molecular$target_gene), decreasing = TRUE))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L || !args[1] %in% c("reverse", "phenome"))
    stop("Usage: Rscript secondary.R reverse KUNKLE.csv FINNGEN.csv | phenome ENDPOINTS.csv MEMBERSHIP.csv")
  if (args[1] == "reverse") {
    result <- rbind(reverse_mr(args[2], "Kunkle"), reverse_mr(args[3], "FinnGen"))
    write.csv(result, stdout(), row.names = FALSE)
  } else {
    phenome(args[2], args[3])
  }
}


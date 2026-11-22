# Lead-variant expression comparison across the SingleBrain cell groups.
# Rscript brain_expression.R groups.csv lead_expression.csv
# groups.csv: cell, level (class or subtype), regional_file, top_file.
# Paths to SingleBrain tab-delimited summaries are relative to the working directory.

brain_lead <- function(cell, level, regional_file, top_file) {
  gene <- "ENSG00000159164.10"
  gene_rows <- read.delim(regional_file, check.names = FALSE)
  lead <- subset(gene_rows, feature == gene & variant_id == "rs45548131")
  top <- subset(read.delim(top_file, check.names = FALSE), feature == gene)
  if (nrow(lead) != 1L || nrow(top) != 1L)
    stop("Expected one lead-variant row and one gene summary for ", cell)
  stopifnot(setequal(c(lead$ref, lead$alt), c("A", "G")), lead$Allele %in% c("A", "G"),
            is.finite(lead$fixed_beta), is.finite(lead$fixed_sd), lead$fixed_sd > 0,
            is.finite(lead$Fixed_P), lead$Fixed_P >= 0, lead$Fixed_P <= 1,
            is.finite(lead$Random_P), lead$Random_P >= 0, lead$Random_P <= 1)
  beta <- if (lead$Allele == "G") lead$fixed_beta else -lead$fixed_beta
  data.frame(cell, level, rsid = "rs45548131", ea = "G", oa = "A",
             beta, se = lead$fixed_sd, lower = beta - 1.96 * lead$fixed_sd,
             upper = beta + 1.96 * lead$fixed_sd, p_fixed = lead$Fixed_P,
             p_random = lead$Random_P, gene_q = top$qval)
}

brain_expression <- function(groups) {
  cols <- c("cell", "level", "regional_file", "top_file")
  if (!all(cols %in% names(groups))) stop("Required columns: ", paste(cols, collapse = ", "))
  stopifnot(!anyDuplicated(groups$cell), nrow(groups) == 35,
            sum(groups$level == "class") == 7, sum(groups$level == "subtype") == 28)
  rows <- Map(brain_lead, groups$cell, groups$level, groups$regional_file, groups$top_file)
  out <- do.call(rbind, rows)
  n <- ifelse(out$level == "class", 7L, 28L)
  out$p_random_family <- pmin(1, n * out$p_random)
  out$p_fixed_family <- pmin(1, n * out$p_fixed)
  out$p_random_all <- pmin(1, 35L * out$p_random)
  out
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2) stop("Usage: Rscript brain_expression.R groups.csv output.csv")
  results <- brain_expression(read.csv(args[1]))
  # OUTPUT CLASSIFICATION: SAFE TO DOWNLOAD (published aggregate eQTL data)
  write.csv(results, args[2], row.names = FALSE)
}


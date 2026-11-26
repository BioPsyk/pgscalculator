#!/usr/bin/env Rscript
# Compare per-individual PGS across methods / pipeline versions.
#
# Usage:
#   Rscript scripts/compare_pgs_scores.R name=path.gz [name=path.gz ...]
#   Rscript scripts/compare_pgs_scores.R --png out.png name=path.gz ...
#
# Score column is auto-detected: SCORE_SUM (scores_*.gz) or SCORE1_SUM (bench_score_*.gz).
#
# Example (GDK secure, sumstat_5667):
#   NEW=.../out_final_test/sumstats/sumstat_5667
#   OLD=.../johanne-pgscalc-v2/out_johanne/sumstats/sumstat_5667
#   Rscript scripts/compare_pgs_scores.R --png compare_5667.png \
#     new_sbayesr=${NEW}/scores_sbayesr.gz \
#     new_ldpred2=${NEW}/scores_ldpred2.gz \
#     old_sbayesr=${OLD}/scores.gz \
#     new_bench_sbayesr=${NEW}/bench_score_sbayesr.gz \
#     new_bench_ldpred2=${NEW}/bench_score_ldpred2.gz \
#     old_bench_sbayesr=${OLD}/bench_score.gz

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  stop("Usage: compare_pgs_scores.R [--png out.png] name=path.gz [name=path.gz ...]", call. = FALSE)
}

png_out <- NULL
pairs <- character()
i <- 1L
while (i <= length(args)) {
  a <- args[[i]]
  if (a %in% c("--png", "-o")) {
    if (i == length(args)) stop("--png requires an output path", call. = FALSE)
    png_out <- args[[i + 1L]]
    i <- i + 2L
    next
  }
  if (!grepl("=", a, fixed = TRUE)) {
    stop("Expected name=path argument, got: ", a, call. = FALSE)
  }
  pairs <- c(pairs, a)
  i <- i + 1L
}
if (!length(pairs)) stop("No name=path.gz score files provided", call. = FALSE)

read_score <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path, call. = FALSE)
  df <- read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  names(df) <- sub("^#", "", names(df))
  iid_col <- grep("^IID$", names(df), value = TRUE)[1]
  score_col <- grep("^SCORE_SUM$|^SCORE1_SUM$", names(df), value = TRUE)[1]
  if (is.na(iid_col) || is.na(score_col)) {
    stop("Could not find IID + SCORE_SUM/SCORE1_SUM in ", path,
         "\nColumns: ", paste(names(df), collapse = ", "), call. = FALSE)
  }
  out <- data.frame(
    IID = as.character(df[[iid_col]]),
    score = as.numeric(df[[score_col]]),
    stringsAsFactors = FALSE
  )
  if ("ALLELE_CT" %in% names(df)) out$ALLELE_CT <- as.numeric(df$ALLELE_CT)
  if ("N_VARIANTS" %in% names(df)) out$N_VARIANTS <- as.numeric(df$N_VARIANTS)
  attr(out, "score_col") <- score_col
  attr(out, "path") <- path
  out
}

parse_pair <- function(s) {
  j <- regexpr("=", s, fixed = TRUE)
  list(name = substr(s, 1L, j - 1L), path = substr(s, j + 1L, nchar(s)))
}

scores <- list()
meta <- list()
for (p in pairs) {
  pr <- parse_pair(p)
  if (!nzchar(pr$name)) stop("Empty name in: ", p, call. = FALSE)
  if (pr$name %in% names(scores)) stop("Duplicate label: ", pr$name, call. = FALSE)
  df <- read_score(pr$path)
  scores[[pr$name]] <- df
  meta[[pr$name]] <- list(
    path = normalizePath(pr$path),
    score_col = attr(df, "score_col"),
    n = nrow(df),
    n_na = sum(!is.finite(df$score)),
    mean = mean(df$score, na.rm = TRUE),
    sd = sd(df$score, na.rm = TRUE),
    median = median(df$score, na.rm = TRUE),
    allele_ct = if ("ALLELE_CT" %in% names(df)) {
      unique_ct <- unique(df$ALLELE_CT[!is.na(df$ALLELE_CT)])
      if (length(unique_ct) == 1L) unique_ct else paste0("mixed(", length(unique_ct), ")")
    } else NA,
    n_variants = if ("N_VARIANTS" %in% names(df)) {
      unique_ct <- unique(df$N_VARIANTS[!is.na(df$N_VARIANTS)])
      if (length(unique_ct) == 1L) unique_ct else paste0("mixed(", length(unique_ct), ")")
    } else NA
  )
}

cat("================================================================================\n")
cat("PGS score comparison\n")
cat("================================================================================\n\n")

cat("Per-file summary\n")
cat(sprintf("%-22s %8s %8s %10s %10s %10s %12s %12s\n",
            "label", "n", "n_na", "mean", "sd", "median", "ALLELE_CT", "N_VARIANTS"))
for (nm in names(meta)) {
  m <- meta[[nm]]
  cat(sprintf("%-22s %8d %8d %10.4f %10.4f %10.4f %12s %12s\n",
              nm, m$n, m$n_na, m$mean, m$sd, m$median,
              ifelse(is.na(m$allele_ct), "-", as.character(m$allele_ct)),
              ifelse(is.na(m$n_variants), "-", as.character(m$n_variants))))
}
cat("\nPaths:\n")
for (nm in names(meta)) cat(sprintf("  %-20s %s  [%s]\n", nm, meta[[nm]]$path, meta[[nm]]$score_col))

# Inner-join all on IID for pairwise metrics on the common sample set.
merged <- NULL
for (nm in names(scores)) {
  piece <- scores[[nm]][, c("IID", "score")]
  names(piece)[2] <- nm
  merged <- if (is.null(merged)) piece else merge(merged, piece, by = "IID")
}
labs <- names(scores)
n_common <- nrow(merged)
cat(sprintf("\nCommon IIDs across all inputs: %d\n", n_common))
if (n_common < 3L) stop("Need >= 3 overlapping IIDs for correlations", call. = FALSE)

mat <- as.matrix(merged[, labs, drop = FALSE])
storage.mode(mat) <- "double"

pearson <- cor(mat, use = "pairwise.complete.obs", method = "pearson")
spearman <- cor(mat, use = "pairwise.complete.obs", method = "spearman")

fmt_mat <- function(m) {
  round(m, 4)
}

cat("\nPearson r (pairwise complete):\n")
print(fmt_mat(pearson))
cat("\nSpearman rho (pairwise complete):\n")
print(fmt_mat(spearman))

# Pairwise detail table
pair_rows <- list()
for (a in seq_along(labs)) {
  for (b in seq_along(labs)) {
    if (b <= a) next
    x <- mat[, a]
    y <- mat[, b]
    ok <- is.finite(x) & is.finite(y)
    n <- sum(ok)
    xa <- x[ok]; ya <- y[ok]
    r <- if (n >= 3L) cor(xa, ya, method = "pearson") else NA_real_
    rho <- if (n >= 3L) cor(xa, ya, method = "spearman") else NA_real_
    # Mean absolute difference of z-scored scores (scale-invariant disagreement)
    zx <- as.numeric(scale(xa)); zy <- as.numeric(scale(ya))
    mad_z <- mean(abs(zx - zy))
    # Concordance of top/bottom 10% tails
    k <- max(1L, floor(0.1 * n))
    top_x <- names(sort(setNames(xa, seq_along(xa)), decreasing = TRUE))[seq_len(k)]
    top_y <- names(sort(setNames(ya, seq_along(ya)), decreasing = TRUE))[seq_len(k)]
    bot_x <- names(sort(setNames(xa, seq_along(xa)), decreasing = FALSE))[seq_len(k)]
    bot_y <- names(sort(setNames(ya, seq_along(ya)), decreasing = FALSE))[seq_len(k)]
    top_j <- length(intersect(top_x, top_y)) / k
    bot_j <- length(intersect(bot_x, bot_y)) / k
    pair_rows[[length(pair_rows) + 1L]] <- data.frame(
      a = labs[[a]], b = labs[[b]], n = n,
      pearson = r, spearman = rho,
      mean_abs_zdiff = mad_z,
      top10_jaccard = top_j,
      bottom10_jaccard = bot_j,
      stringsAsFactors = FALSE
    )
  }
}
pair_df <- do.call(rbind, pair_rows)

cat("\nPairwise metrics (common IIDs for each pair):\n")
cat(sprintf("%-20s %-20s %8s %9s %9s %14s %14s %14s\n",
            "a", "b", "n", "pearson", "spearman", "mean|Δz|", "top10_jacc", "bot10_jacc"))
for (i in seq_len(nrow(pair_df))) {
  r <- pair_df[i, ]
  cat(sprintf("%-20s %-20s %8d %9.4f %9.4f %14.4f %14.4f %14.4f\n",
              r$a, r$b, r$n, r$pearson, r$spearman,
              r$mean_abs_zdiff, r$top10_jaccard, r$bottom10_jaccard))
}

# Highlight expected near-identity: new vs old sBayesR
cat("\nInterpretation hints\n")
cat("- new_sbayesr vs old_sbayesr: expect Pearson ≈ 1.0 (same method / known-good reference)\n")
cat("- new_ldpred2 vs new_sbayesr: moderate-high positive r is typical; scales differ by design\n")
cat("- ALLELE_CT / N_VARIANTS differ across methods when LD reference variant sets differ\n")
cat("- mean|Δz| near 0 and high top/bottom 10% Jaccard ⇒ similar ranking after scaling\n")

if (!is.null(png_out)) {
  panel_cor <- function(x, y, ...) {
    usr <- par("usr"); on.exit(par(usr))
    par(usr = c(0, 1, 0, 1))
    r <- cor(x, y, use = "complete.obs")
    text(0.5, 0.5, sprintf("r=%.3f", r),
         cex = 1.1 + abs(r), col = ifelse(r >= 0, "#1f6feb", "#d1242f"))
  }
  panel_hist <- function(x, ...) {
    usr <- par("usr"); on.exit(par(usr))
    par(usr = c(usr[1:2], 0, 1.5))
    h <- hist(x, plot = FALSE)
    y <- h$counts / max(h$counts)
    rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], y, col = "#c8d6f0", border = "white")
  }
  panel_pts <- function(x, y, ...) {
    points(x, y, pch = 16, cex = 0.3, col = adjustcolor("#333333", 0.3))
    fit <- tryCatch(lm(y ~ x), error = function(e) NULL)
    if (!is.null(fit)) abline(fit, col = "#d1242f", lwd = 1.4)
  }
  nlab <- length(labs)
  side <- max(1200, 350 * nlab)
  png(png_out, width = side, height = side, res = 140)
  pairs(mat, labels = labs,
        lower.panel = panel_pts, upper.panel = panel_cor, diag.panel = panel_hist,
        main = sprintf("PGS comparison (n=%d common IIDs)", n_common))
  invisible(dev.off())
  cat(sprintf("\nWrote plot: %s\n", normalizePath(png_out)))
}

# Machine-readable TSV beside the PNG (or cwd)
tsv_out <- if (!is.null(png_out)) {
  sub("\\.png$", ".tsv", png_out, ignore.case = TRUE)
} else {
  "compare_pgs_scores.tsv"
}
if (identical(tsv_out, png_out)) tsv_out <- paste0(png_out, ".tsv")
write.table(pair_df, file = tsv_out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Wrote pairwise TSV: %s\n", normalizePath(tsv_out)))
cat("Done.\n")

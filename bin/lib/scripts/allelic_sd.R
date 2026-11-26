# Allelic-SD check shared by LDpred2 (after LD match) and sBayesR (on the
# filtered sumstat). Same four rules as the bigsnpr LDpred2 vignette.
#
# A sumstat stops when at least ALLELIC_SD_STOP of the tested variants fail.
# The fraction is always written to the log path. Fractions below the stop
# are not warnings.

ALLELIC_SD_STOP <- 0.20

allelic_sd_trait_type <- function(x) {
    t <- tolower(trimws(as.character(if (is.null(x) || length(x) == 0) "" else x)))
    if (!nzchar(t) || is.na(t)) return("case-control")
    if (t %in% c("quantitative", "continuous", "qt", "quant")) return("quantitative")
    if (t %in% c("case-control", "casecontrol", "binary", "cc", "logistic")) {
        return("case-control")
    }
    "case-control"
}

# beta, se, n, af are parallel vectors. NA comparisons are not outliers.
# n_tested is the length of those vectors (the matched set).
allelic_sd_assess <- function(beta, se, n, af, trait_type) {
    beta <- as.numeric(beta)
    se <- as.numeric(se)
    n <- as.numeric(n)
    af <- as.numeric(af)
    n_tested <- length(beta)
    trait <- allelic_sd_trait_type(trait_type)
    denom <- sqrt(n * se^2 + beta^2)
    sd_y_est <- NA_real_
    if (identical(trait, "quantitative")) {
        sd_y_est <- as.numeric(stats::quantile(
            sqrt(0.5 * (n * se^2 + beta^2)),
            probs = 0.01,
            na.rm = TRUE,
            names = FALSE
        ))
        if (!is.finite(sd_y_est) || sd_y_est <= 0) {
            return(list(
                ok = FALSE,
                error = sprintf("Could not estimate sd(y) for quantitative allelic SD QC (got %s)", sd_y_est),
                trait_type = trait
            ))
        }
        sd_ss <- sd_y_est / denom
    } else {
        sd_ss <- 2 / denom
    }
    sd_ref <- sqrt(2 * af * (1 - af))
    is_bad <- sd_ss < 0.5 * sd_ref |
        sd_ss > sd_ref + 0.1 |
        sd_ss < 0.05 |
        sd_ref < 0.05
    n_outlier <- sum(is_bad, na.rm = TRUE)
    fraction <- if (n_tested > 0) n_outlier / n_tested else NA_real_
    action <- if (is.finite(fraction) && fraction >= ALLELIC_SD_STOP) "stop" else "continue"
    list(
        ok = TRUE,
        trait_type = trait,
        sd_y_est = sd_y_est,
        is_bad = is_bad,
        n_tested = n_tested,
        n_outlier = n_outlier,
        fraction = fraction,
        action = action
    )
}

write_allelic_sd_log <- function(path, method, assessed) {
    if (is.null(path) || length(path) != 1 || is.na(path) || !nzchar(path)) {
        return(invisible(FALSE))
    }
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    fraction <- if (is.finite(assessed$fraction)) sprintf("%.6f", assessed$fraction) else "NA"
    lines <- c(
        sprintf("method: %s", method),
        sprintf("n_tested: %d", assessed$n_tested),
        sprintf("n_outlier: %d", assessed$n_outlier),
        sprintf("fraction: %s", fraction),
        sprintf("stop_at: %.2f", ALLELIC_SD_STOP),
        sprintf("action: %s", assessed$action)
    )
    writeLines(lines, path)
    invisible(TRUE)
}

# CLI: assess chr*_filtered.tsv (B, SE, N, EAF) and write the log.
# Exit 2 when the fraction reaches the stop. Exit 0 when the run may continue.
if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    opt <- list(filtered_dir = "", trait_type = "", log = "", method = "sbayesr")
    i <- 1L
    while (i <= length(args)) {
        key <- args[[i]]
        if (i == length(args)) stop(sprintf("Missing value for %s", key))
        val <- args[[i + 1L]]
        if (key == "--filtered-dir") opt$filtered_dir <- val
        else if (key == "--trait-type") opt$trait_type <- val
        else if (key == "--log") opt$log <- val
        else if (key == "--method") opt$method <- val
        else stop(sprintf("Unknown argument %s", key))
        i <- i + 2L
    }
    if (!nzchar(opt$filtered_dir)) stop("--filtered-dir is required")
    if (!nzchar(opt$log)) stop("--log is required")
    files <- Sys.glob(file.path(opt$filtered_dir, "chr*_filtered.tsv"))
    if (length(files) == 0) stop(sprintf("No chr*_filtered.tsv in %s", opt$filtered_dir))
    parts <- lapply(files, function(f) {
        dt <- utils::read.delim(f, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
        need <- c("B", "SE", "N", "EAF")
        missing <- setdiff(need, names(dt))
        if (length(missing) > 0) {
            stop(sprintf("%s is missing column(s): %s", basename(f), paste(missing, collapse = ", ")))
        }
        dt[, need, drop = FALSE]
    })
    raw <- do.call(rbind, parts)
    assessed <- allelic_sd_assess(raw$B, raw$SE, raw$N, raw$EAF, opt$trait_type)
    if (!isTRUE(assessed$ok)) stop(assessed$error)
    write_allelic_sd_log(opt$log, opt$method, assessed)
    if (identical(assessed$action, "stop")) {
        quit(status = 2L, save = "no")
    }
    quit(status = 0L, save = "no")
}

# Chain selection for LDpred2-auto. No package dependencies, so unit tests can
# source this file without bigsnpr.

# A chain is kept only when every stored path point and every effect is finite,
# and the existing bounds still hold. One missing path point drops the chain.
# An empty path does not pass: all(logical(0)) is TRUE in R.
chain_auto_ok <- function(auto) {
    h2 <- auto$path_h2_est
    p <- auto$path_p_est
    beta <- auto$beta_est
    postp <- auto$postp_est
    if (is.null(h2) || is.null(p) || is.null(beta) || is.null(postp)) {
        return(FALSE)
    }
    h2 <- as.numeric(h2)
    p <- as.numeric(p)
    beta <- as.numeric(beta)
    postp <- as.numeric(postp)
    if (length(h2) < 1L || length(p) < 1L || length(beta) < 1L) {
        return(FALSE)
    }
    if (length(beta) != length(postp)) {
        return(FALSE)
    }
    all(is.finite(h2) & h2 > 0) &&
        all(is.finite(p) & p < 0.5 & p > 1e-4) &&
        all(is.finite(beta)) &&
        all(is.finite(postp))
}

# sapply() on a single chain returns a vector. rowMeans() needs a matrix.
as_chain_matrix <- function(columns) {
    if (is.null(dim(columns))) {
        return(cbind(columns))
    }
    columns
}

get_betas_auto <- function(multi_auto) {
    keep <- which(vapply(multi_auto, chain_auto_ok, logical(1)))
    if (length(keep) == 0L) {
        return(list(beta = NULL, postp = NULL, keep = keep))
    }
    beta_mat <- as_chain_matrix(sapply(multi_auto[keep], function(auto) auto$beta_est))
    postp_mat <- as_chain_matrix(sapply(multi_auto[keep], function(auto) auto$postp_est))
    list(
        beta = rowMeans(beta_mat),
        postp = rowMeans(postp_mat),
        keep = keep
    )
}

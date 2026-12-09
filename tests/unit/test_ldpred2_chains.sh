#!/usr/bin/env bash
# LDpred2-auto keeps a chain only when its paths and effects are finite.
# One chain with NA effects must not blank the mean of the other chains.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
if ! command -v Rscript >/dev/null 2>&1; then
    conda_rscript="${HOME}/miniconda3/envs/vcf_comparison_r/bin/Rscript"
    if [[ -x "$conda_rscript" ]]; then
        export PATH="$(dirname "$conda_rscript"):${PATH}"
    fi
fi

failures=0

assert_eq() {
    local label="$1" got="$2" want="$3"
    if [[ "$got" != "$want" ]]; then
        echo "- [FAIL] ${label}: got '${got}', want '${want}'"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

output=$(Rscript -e '
source("'"${PROJECT_DIR}"'/bin/lib/scripts/ldpred2_chains.R")
ok <- function(beta) {
    list(
        path_h2_est = c(0.1, 0.12),
        path_p_est = c(0.02, 0.03),
        beta_est = beta,
        postp_est = c(0.4, 0.5)
    )
}
dead <- ok(c(NA_real_, NA_real_))
dead$path_h2_est[2] <- NA_real_
good <- ok(c(0.2, -0.4))
other <- ok(c(0.4, -0.2))
other$path_p_est <- c(0.01, 0.02)

mixed <- get_betas_auto(list(good, dead, other))
stopifnot(identical(as.integer(mixed$keep), c(1L, 3L)))
stopifnot(all(abs(mixed$beta - c(0.3, -0.3)) < 1e-12))
stopifnot(all(is.finite(mixed$postp)))

only <- get_betas_auto(list(dead, good))
stopifnot(identical(as.integer(only$keep), 2L))
stopifnot(all(abs(only$beta - c(0.2, -0.4)) < 1e-12))

none <- get_betas_auto(list(dead, dead))
stopifnot(is.null(none$beta))
stopifnot(length(none$keep) == 0L)

path_only <- ok(c(0.1, 0.1))
path_only$path_p_est[1] <- NA_real_
stopifnot(!chain_auto_ok(path_only))

empty_path <- ok(c(0.1, 0.1))
empty_path$path_h2_est <- numeric(0)
stopifnot(!chain_auto_ok(empty_path))

high_p <- ok(c(0.1, 0.1))
high_p$path_p_est <- c(0.6, 0.6)
stopifnot(!chain_auto_ok(high_p))

partial <- ok(c(0.1, NA_real_))
stopifnot(!chain_auto_ok(partial))

cat("PASS\n")
')

assert_eq "chain keep script" "$output" "PASS"

if [[ "$failures" -ne 0 ]]; then
    echo "FAILED: ${failures}"
    exit 1
fi
echo "All LDpred2 chain-keep tests passed."

#!/usr/bin/env bash
# The allelic SD gate stops at 20% and only records a smaller fraction.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
export SCRIPT_DIR="${PROJECT_DIR}/bin"
if ! command -v Rscript >/dev/null 2>&1; then
    conda_rscript="${HOME}/miniconda3/envs/vcf_comparison_r/bin/Rscript"
    if [[ -x "$conda_rscript" ]]; then
        export PATH="$(dirname "$conda_rscript"):${PATH}"
    fi
fi
# shellcheck source=../../bin/lib/common.sh
source "${PROJECT_DIR}/bin/lib/common.sh"
# shellcheck source=../../bin/lib/steps/calc_posteriors.sh
source "${PROJECT_DIR}/bin/lib/steps/calc_posteriors.sh"

tmpdir=""
failures=0

cleanup() {
    [[ -n "$tmpdir" && -d "$tmpdir" ]] && rm -rf "$tmpdir"
}
trap cleanup EXIT

assert_eq() {
    local label="$1" got="$2" want="$3"
    if [[ "$got" != "$want" ]]; then
        echo "- [FAIL] ${label}: got '${got}', want '${want}'"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

assert_no_warn() {
    local label="$1" text="$2"
    if grep -q 'WARN' <<< "$text"; then
        echo "- [FAIL] ${label}: output contains WARN"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

write_filtered() {
    local path="$1" n_good="$2" n_bad="$3"
    local i
    printf 'CHR\tPOS\tRSID\tEffectAllele\tOtherAllele\tEAF\tB\tSE\tP\tN\n' > "$path"
    for ((i = 1; i <= n_good; i++)); do
        printf '22\t%d\trsG%d\tA\tG\t0.5\t2\t0.2\t0.01\t100\n' "$i" "$i" >> "$path"
    done
    for ((i = 1; i <= n_bad; i++)); do
        printf '22\t%d\trsB%d\tA\tG\t0.5\t0\t0.2\t0.01\t10000\n' "$((100000 + i))" "$i" >> "$path"
    done
}

run_gate() {
    local name="$1" n_good="$2" n_bad="$3"
    local sumstat="${tmpdir}/${name}"
    mkdir -p "${sumstat}/work/filtered_sbayesr"
    write_filtered "${sumstat}/work/filtered_sbayesr/chr22_filtered.tsv" "$n_good" "$n_bad"
    local rc=0
    local output
    output=$(gate_allelic_sd "sbayesr" "${sumstat}/work/filtered_sbayesr" "$sumstat" 2>&1) || rc=$?
    printf '%s\n' "$rc"
    printf '%s\n' "$output"
}

echo ">> Test allelic SD gate"

tmpdir=$(mktemp -d)

stop_out=$(run_gate stop 80 20)
assert_eq "20 of 100 stops" "$(head -1 <<< "$stop_out")" "1"
assert_eq "stop fraction" "$(awk -F': ' '$1=="fraction"{print $2}' "${tmpdir}/stop/details/allelic_sd_sbayesr.log")" "0.200000"
assert_eq "stop action" "$(awk -F': ' '$1=="action"{print $2}' "${tmpdir}/stop/details/allelic_sd_sbayesr.log")" "stop"
assert_no_warn "stop is an error, not a warning" "$(tail -n +2 <<< "$stop_out")"

keep_out=$(run_gate keep 81 19)
assert_eq "19 of 100 continues" "$(head -1 <<< "$keep_out")" "0"
assert_eq "19 percent fraction" "$(awk -F': ' '$1=="fraction"{print $2}' "${tmpdir}/keep/details/allelic_sd_sbayesr.log")" "0.190000"
assert_eq "19 percent action" "$(awk -F': ' '$1=="action"{print $2}' "${tmpdir}/keep/details/allelic_sd_sbayesr.log")" "continue"
assert_no_warn "no warning at 19 percent" "$(tail -n +2 <<< "$keep_out")"

low_out=$(run_gate low 90 10)
assert_eq "10 of 100 continues" "$(head -1 <<< "$low_out")" "0"
assert_eq "10 percent fraction" "$(awk -F': ' '$1=="fraction"{print $2}' "${tmpdir}/low/details/allelic_sd_sbayesr.log")" "0.100000"
assert_no_warn "no warning at 10 percent" "$(tail -n +2 <<< "$low_out")"

if [[ $failures -ne 0 ]]; then
    echo "FAILED: ${failures}"
    exit 1
fi
echo "OK"

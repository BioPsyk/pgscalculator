#!/usr/bin/env bash
# finalize-output copies raw per-chromosome posterior tables into details/.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"
source "${PROJECT_DIR}/bin/lib/steps/finalize_output.sh"

VERBOSE=0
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

assert_file() {
    local label="$1" f="$2"
    if [[ -f "$f" ]]; then
        echo "- [OK] ${label}"
    else
        echo "- [FAIL] ${label}: missing ${f}"
        failures=$((failures + 1))
    fi
}

assert_missing() {
    local label="$1" f="$2"
    if [[ -e "$f" ]]; then
        echo "- [FAIL] ${label}: ${f} should not exist"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

echo ">> Test publish_posterior_files"

tmpdir=$(mktemp -d)
sumstat_dir="${tmpdir}/sumstat"
details_dir="${sumstat_dir}/details"
work="${sumstat_dir}/work"
mkdir -p "${work}/posteriors" "${work}/posteriors_ldpred2" "$details_dir"

cat > "${work}/posteriors/chr22.snpRes" <<'EOF'
SNP A1 A2 b se pval Freq N effect pj
rs1 A G 0.1 0.2 0.3 0.4 100 0.01 0.5
rs2 T C 0.1 0.2 0.3 0.4 100 0.02 0.6
EOF
printf 'SNP A1 A2 b se pval Freq N effect pj\n' > "${work}/posteriors/chr21.snpRes"

cat > "${work}/posteriors_ldpred2/chr22.snpRes" <<'EOF'
Id Name Chrom Position A1 A2 A1Frq A1Effect SE PIP LastSampleEff
1 rs1 22 100 A G 0.2 0.01 NA 0.5 0.01
EOF

publish_posterior_files "$sumstat_dir" "$details_dir"

assert_file "sbayesr chr22 copied" "${details_dir}/posteriors/sbayesr/chr22.snpRes"
assert_file "ldpred2 chr22 copied" "${details_dir}/posteriors/ldpred2/chr22.snpRes"
if cmp -s "${work}/posteriors/chr22.snpRes" "${details_dir}/posteriors/sbayesr/chr22.snpRes"; then
    echo "- [OK] sbayesr copy is byte-identical"
else
    echo "- [FAIL] sbayesr copy differs from work/"
    failures=$((failures + 1))
fi

sbayesr_rows=$(awk -F'\t' '$1=="chr22.snpRes" {print $2}' "${details_dir}/posteriors/sbayesr/files.tsv")
empty_rows=$(awk -F'\t' '$1=="chr21.snpRes" {print $2}' "${details_dir}/posteriors/sbayesr/files.tsv")
ld_rows=$(awk -F'\t' '$1=="chr22.snpRes" {print $2}' "${details_dir}/posteriors/ldpred2/files.tsv")
assert_eq "sbayesr chr22 variant rows" "$sbayesr_rows" "2"
assert_eq "header-only posterior counts as 0" "$empty_rows" "0"
assert_eq "ldpred2 chr22 variant rows" "$ld_rows" "1"

# A later publish drops chromosomes that are no longer in work/.
rm -f "${work}/posteriors/chr21.snpRes"
publish_posterior_files "$sumstat_dir" "$details_dir"
assert_missing "stale chr21 removed from details" "${details_dir}/posteriors/sbayesr/chr21.snpRes"
assert_file "chr22 kept on republish" "${details_dir}/posteriors/sbayesr/chr22.snpRes"

if [[ $failures -gt 0 ]]; then
    echo "Tests failed: ${failures}"
    exit 1
fi
echo "All publish-posterior tests passed."

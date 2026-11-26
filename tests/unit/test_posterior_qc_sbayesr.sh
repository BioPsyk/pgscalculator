#!/usr/bin/env bash
# Unit tests for sBayesR posterior QC helpers and dual-score discovery.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"
source "${PROJECT_DIR}/bin/lib/steps/qc_posteriors_sbayesr.sh"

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

assert_true() {
    local label="$1"
    shift
    if "$@"; then
        echo "- [OK] ${label}"
    else
        echo "- [FAIL] ${label}"
        failures=$((failures + 1))
    fi
}

assert_false() {
    local label="$1"
    shift
    if "$@"; then
        echo "- [FAIL] ${label} (expected false)"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

echo ">> Test sBayesR posterior QC"

# Config parsing for nested posterior_qc
tmpdir=$(mktemp -d)
cfg="${tmpdir}/cfg.yaml"
cat > "$cfg" <<'EOF'
sbayesr:
  ld_build: GRCh37
  posterior_qc:
    enabled: true
    effect_vs_beta_factor: 5
EOF
parse_config "$cfg"
assert_eq "CFG enabled" "${CFG_SBAYESR_POSTERIOR_QC_ENABLED}" "true"
assert_eq "CFG factor" "${CFG_SBAYESR_POSTERIOR_QC_EFFECT_VS_BETA_FACTOR}" "5"
assert_true "enabled helper" sbayesr_posterior_qc_enabled
assert_eq "factor helper" "$(sbayesr_posterior_qc_factor)" "5"

unset CFG_SBAYESR_POSTERIOR_QC_ENABLED CFG_SBAYESR_POSTERIOR_QC_EFFECT_VS_BETA_FACTOR
export CFG_SBAYESR_POSTERIOR_QC_ENABLED=false
assert_false "disabled helper" sbayesr_posterior_qc_enabled

# Naming helpers
assert_eq "qcd scores dir" "$(method_scores_dir_name sbayesr_qcd)" "scores_sbayesr_qcd"
assert_eq "qcd mapped dir" "$(method_posteriors_mapped_dir_name sbayesr_qcd)" "posteriors_mapped_sbayesr_qcd"
assert_eq "qcd scores gz" "$(method_scores_gz_name sbayesr_qcd)" "scores_sbayesr_qcd.gz"
assert_eq "ldpred2 qcd scores dir" "$(method_scores_dir_name ldpred2_qcd)" "scores_ldpred2_qcd"
assert_eq "ldpred2 qcd mapped dir" "$(method_posteriors_mapped_dir_name ldpred2_qcd)" "posteriors_mapped_ldpred2_qcd"
assert_eq "ldpred2 qcd scores gz" "$(method_scores_gz_name ldpred2_qcd)" "scores_ldpred2_qcd.gz"
export CFG_LDPRED2_LD_DIR=/data/ldpred2/hm3_plus
export CFG_LDPRED2_LD_META_FILE=/data/ldpred2/hm3_plus/map_hm3_plus.rds
init_product_selection "ldpred2:qc"
assert_true "ldpred2 qc product enables flag" posterior_qc_enabled ldpred2
assert_eq "ldpred2 qc factor default" "$(posterior_qc_factor ldpred2)" "5"

# Per-chr QC: |Effect| > 5*|B| flags and drops
mapped="${tmpdir}/chr22.snpRes"
matched="${tmpdir}/chr22_matched.tsv"
qcd="${tmpdir}/chr22_qcd.snpRes"
qct="${tmpdir}/chr22_qc.tsv"
cat > "$mapped" <<'EOF'
ID	A1	A2	Freq	Effect	SE	PIP
g1	A	G	0.1	0.01	NA	0.5
g2	C	T	0.2	1.0	NA	0.5
g3	A	T	0.3	0.05	NA	0.5
EOF
cat > "$matched" <<'EOF'
GENO_ID	B	SE
g1	0.01	0.1
g2	0.01	0.1
g3	0.10	0.1
EOF

counts=$(qc_posteriors_chr 22 "$mapped" "$matched" "$qcd" "$qct" 5 | tr '\t' ' ')
assert_eq "counts" "$counts" "3 1 2"
# g2 flagged (1.0 > 5*0.01); g1 and g3 kept
kept_ids=$(tail -n +2 "$qcd" | awk -F'\t' '{print $1}' | tr '\n' ' ' | awk '{$1=$1;print}')
assert_eq "kept ids" "$kept_ids" "g1 g3"
flag_g2=$(awk -F'\t' '$1=="g2" {print $4}' "$qct")
assert_eq "g2 flagged" "$flag_g2" "1"
five_g2=$(awk -F'\t' '$1=="g2" {print $5}' "$qct")
ratio_g2=$(awk -F'\t' '$1=="g2" {print $6}' "$qct")
assert_eq "g2 five x abs B" "$five_g2" "0.05"
assert_eq "g2 abs ratio" "$ratio_g2" "100"

# Discovery of qcd scores
sumstat_dir="${tmpdir}/sumstats/trait1"
work="${sumstat_dir}/work"
mkdir -p "${work}/scores" "${work}/scores_sbayesr_qcd"
echo -e "FID\tIID\tSCORE1_SUM" > "${work}/scores/chr22.sscore"
echo "0 s1 1.0" >> "${work}/scores/chr22.sscore"
echo -e "FID\tIID\tSCORE1_SUM" > "${work}/scores_sbayesr_qcd/chr22.sscore"
echo "0 s1 0.9" >> "${work}/scores_sbayesr_qcd/chr22.sscore"
export CFG_METHODS="sbayesr"
discovered=$(discover_score_methods "$sumstat_dir")
assert_eq "discover scores" "$discovered" "sbayesr sbayesr_qcd"
ordered=$(order_discovered_score_methods "$discovered")
assert_eq "order scores" "$ordered" "sbayesr sbayesr_qcd"

if [[ $failures -gt 0 ]]; then
    echo "Tests failed: ${failures}"
    exit 1
fi
echo "All posterior QC tests passed."

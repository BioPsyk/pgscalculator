#!/usr/bin/env bash
# Product flags: explicit selection, score invalidation, finalize scope.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"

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

assert_stderr_contains() {
    local label="$1"
    local needle="$2"
    shift 2
    local err
    set +e
    err="$("$@" 2>&1 1>/dev/null)"
    local rc=$?
    set -e
    if [[ $rc -eq 0 || "$err" != *"$needle"* ]]; then
        echo "- [FAIL] ${label}: expected failure containing '${needle}'"
        echo "  rc=${rc}"
        echo "  ${err}"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

echo ">> Test product selection"

tmpdir=$(mktemp -d)

cfg=$(mktemp "${tmpdir}/cfg.XXXX.yaml")
cat > "$cfg" <<'EOF'
outdir: /tmp/out
lddir: /tmp/ld
methods: [sbayesr, ldpred2]
ldpred2:
  ld_dir: /data/ldpred2/hm3_plus
  ld_meta_file: /data/ldpred2/hm3_plus/map_hm3_plus.rds
EOF
parse_config "$cfg"
load_active_methods "" "$cfg"
init_product_selection ""
assert_eq "legacy mode" "${CFG_PRODUCT_MODE}" "legacy"
assert_eq "legacy methods stay" "${CFG_METHODS}" "sbayesr ldpred2"
assert_eq "legacy cli suffix empty" "$(product_cli_suffix)" ""

parse_config "$cfg"
load_active_methods "" "$cfg"
init_product_selection "ldpred2:posteriors ldpred2:benchmark"
assert_eq "explicit mode" "${CFG_PRODUCT_MODE}" "explicit"
assert_eq "explicit methods narrowed" "${CFG_METHODS}" "ldpred2"
assert_eq "ldpred2 posteriors on" "$(product_enabled ldpred2 posteriors && echo yes || echo no)" "yes"
assert_eq "sbayesr posteriors off" "$(product_enabled sbayesr posteriors && echo yes || echo no)" "no"
assert_eq "cli suffix" "$(product_cli_suffix)" " --ldpred2-posteriors --ldpred2-benchmark"
assert_eq "user phases finalize" "$(explicit_user_phases "finalize" && echo yes || echo no)" "yes"
assert_eq "concrete step is not a user phase" "$(explicit_user_phases "calc-posteriors" && echo yes || echo no)" "no"
assert_eq "prep is not a product phase" "$(explicit_user_phases "prep" && echo yes || echo no)" "no"

sumstat="${tmpdir}/sumstats/trait"
work="${sumstat}/work"
mkdir -p \
    "${work}/scores_ldpred2" \
    "${work}/scores_combined_ldpred2" \
    "${work}/benchmark_ldpred2" \
    "${work}/scores" \
    "${work}/posteriors_mapped"
echo score > "${work}/scores_ldpred2/chr22.sscore"
echo bench > "${work}/benchmark_ldpred2/benchmark.sscore"
echo sbayes > "${work}/scores/chr22.sscore"
echo ldpred > "${sumstat}/scores_ldpred2.gz"
echo sbayesgz > "${sumstat}/scores_sbayesr.gz"
echo aug > "${sumstat}/augmented_ldpred2.gz"
echo aug2 > "${sumstat}/augmented_sbayesr.gz"

export FORCE=1
invalidate_posterior_dependent_outputs "$sumstat" "ldpred2"
assert_eq "ldpred2 scores removed" "$( [[ -e ${work}/scores_ldpred2 ]] && echo yes || echo no )" "no"
assert_eq "ldpred2 scores gz removed" "$( [[ -e ${sumstat}/scores_ldpred2.gz ]] && echo yes || echo no )" "no"
assert_eq "ldpred2 benchmark kept" "$( [[ -f ${work}/benchmark_ldpred2/benchmark.sscore ]] && echo yes || echo no )" "yes"
assert_eq "sbayesr scores kept" "$( [[ -f ${work}/scores/chr22.sscore ]] && echo yes || echo no )" "yes"
assert_eq "sbayesr scores gz kept" "$( [[ -f ${sumstat}/scores_sbayesr.gz ]] && echo yes || echo no )" "yes"
assert_eq "augmented files kept" "$( [[ -f ${sumstat}/augmented_ldpred2.gz && -f ${sumstat}/augmented_sbayesr.gz ]] && echo yes || echo no )" "yes"

export FORCE=0
mkdir -p "${work}/scores_ldpred2"
echo score > "${work}/scores_ldpred2/chr22.sscore"
invalidate_posterior_dependent_outputs "$sumstat" "ldpred2"
assert_eq "no delete without force" "$( [[ -f ${work}/scores_ldpred2/chr22.sscore ]] && echo yes || echo no )" "yes"

# Benchmark requested but bench_score file missing -> finalize must refresh.
rm -f "${sumstat}/bench_score_ldpred2.gz"
assert_eq "refresh when bench score missing" "$(finalize_method_needs_refresh "$sumstat" ldpred2 && echo yes || echo no)" "yes"
echo benchscore > "${sumstat}/bench_score_ldpred2.gz"
assert_eq "no refresh when bench score exists" "$(finalize_method_needs_refresh "$sumstat" ldpred2 && echo yes || echo no)" "no"

# QC score is written before finalize. Refresh until augmented carries the column.
init_product_selection "sbayesr:qc"
mkdir -p "${work}/posteriors_qc_sbayesr"
echo -e "ID\tB\tEffect\tflagged\nx\t0.1\t0.2\t0" > "${work}/posteriors_qc_sbayesr/chr22_qc.tsv"
echo qcd > "${sumstat}/scores_sbayesr_qcd.gz"
printf 'RSID\tpostEffect\nrs1\t0.1\n' | gzip -c > "${sumstat}/augmented_sbayesr.gz"
assert_eq "refresh when QC column missing" "$(finalize_method_needs_refresh "$sumstat" sbayesr && echo yes || echo no)" "yes"
printf 'RSID\tpostEffect\tposterior_qc_pass\nrs1\t0.1\t1\n' | gzip -c > "${sumstat}/augmented_sbayesr.gz"
assert_eq "no refresh when QC column present" "$(finalize_method_needs_refresh "$sumstat" sbayesr && echo yes || echo no)" "no"

init_product_selection "ldpred2:qc"
mkdir -p "${work}/posteriors_qc_ldpred2"
echo -e "ID\tB\tEffect\tflagged\nx\t0.1\t0.2\t0" > "${work}/posteriors_qc_ldpred2/chr22_qc.tsv"
echo qcd > "${sumstat}/scores_ldpred2_qcd.gz"
printf 'RSID\tpostEffect\nrs1\t0.1\n' | gzip -c > "${sumstat}/augmented_ldpred2.gz"
assert_eq "refresh when LDpred2 QC column missing" "$(finalize_method_needs_refresh "$sumstat" ldpred2 && echo yes || echo no)" "yes"
printf 'RSID\tpostEffect\tposterior_qc_pass\nrs1\t0.1\t1\n' | gzip -c > "${sumstat}/augmented_ldpred2.gz"
assert_eq "no refresh when LDpred2 QC column present" "$(finalize_method_needs_refresh "$sumstat" ldpred2 && echo yes || echo no)" "no"

# Wrapper rejects mixing legacy step names with product flags.
wrap_cfg=$(mktemp "${tmpdir}/wrap.XXXX.yaml")
cat > "$wrap_cfg" <<'EOF'
outdir: /tmp/out
lddir: /tmp/ld
ldpred2:
  ld_dir: /data/ldpred2/hm3_plus
  ld_meta_file: /data/ldpred2/hm3_plus/map_hm3_plus.rds
EOF
assert_stderr_contains "wrapper rejects weights plus product flag" \
    "replace --steps weights" \
    "${PROJECT_DIR}/pgscalculator.sh" --config "$wrap_cfg" --steps weights --ldpred2-posteriors

if [[ $failures -gt 0 ]]; then
    echo "Tests failed: ${failures}"
    exit 1
fi
echo "All product selection tests passed."

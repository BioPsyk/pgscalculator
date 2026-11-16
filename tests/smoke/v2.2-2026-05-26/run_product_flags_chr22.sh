#!/usr/bin/env bash
# Real 1000G chr22 smoke for the product flags.
# Stage 1: posteriors + scores, no benchmark.
# Stage 2: add benchmarks only.
# Stage 3: add sBayesR posterior QC only.
# Stage 4: force-rerun LDpred2 posteriors; sBayesR outputs must stay put
#          and scores_ldpred2.gz must be removed.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PGS_DIR="$(dirname "$(dirname "$(dirname "$SCRIPT_DIR")")")"
WRAPPER="${PGS_DIR}/pgscalculator.sh"
CONFIG="${SCRIPT_DIR}/config.product_flags_chr22.yaml"
SUMSTAT_DIR="${SUMSTAT_DIR:-/faststorage/project/ibp_pipeline_cleansumstats/raw_library/sumstat_clean_library/version_1.12.0/sumstat_5759}"
OUTDIR="${SCRIPT_DIR}/out_product_flags_chr22"
SS_OUT="${OUTDIR}/sumstats/sumstat_5759"

fail=0
chk() {
    if eval "$2"; then
        echo "- [OK] $1"
    else
        echo "- [FAIL] $1"
        fail=$((fail + 1))
    fi
}

md5_of() {
    if [[ -f "$1" ]]; then md5sum "$1" | awk '{print $1}'; else echo MISSING; fi
}

echo "==================================================================="
echo "Product-flag smoke (1000G chr22 / sumstat_5759)"
echo "  wrapper: ${WRAPPER}"
echo "  outdir : ${OUTDIR}"
echo "==================================================================="

[[ -d "$SUMSTAT_DIR" ]] || { echo "FAIL: sumstat missing: ${SUMSTAT_DIR}"; exit 1; }
rm -rf "$OUTDIR"

echo ">> prep"
"$WRAPPER" --config "$CONFIG" --steps prep

echo ">> stage 1: posteriors + scores, no benchmark, no QC"
"$WRAPPER" --config "$CONFIG" --steps sumstat,finalize \
    --sbayesr-posteriors --sbayesr-scores \
    --ldpred2-posteriors --ldpred2-scores \
    -i "$SUMSTAT_DIR"

echo ""
echo "=== after stage 1 ==="
chk "scores_sbayesr.gz" "[[ -f '${SS_OUT}/scores_sbayesr.gz' ]]"
chk "scores_ldpred2.gz" "[[ -f '${SS_OUT}/scores_ldpred2.gz' ]]"
chk "augmented_sbayesr.gz" "[[ -f '${SS_OUT}/augmented_sbayesr.gz' ]]"
chk "augmented_ldpred2.gz" "[[ -f '${SS_OUT}/augmented_ldpred2.gz' ]]"
chk "no bench_score_sbayesr yet" "[[ ! -f '${SS_OUT}/bench_score_sbayesr.gz' ]]"
chk "no bench_score_ldpred2 yet" "[[ ! -f '${SS_OUT}/bench_score_ldpred2.gz' ]]"
chk "no QC scores yet" "[[ ! -f '${SS_OUT}/scores_sbayesr_qcd.gz' ]]"
[[ $fail -eq 0 ]] || { echo "Stage 1 failed"; exit 1; }

SBAYESR_SCORES=$(md5_of "${SS_OUT}/scores_sbayesr.gz")
LDPRED_SCORES=$(md5_of "${SS_OUT}/scores_ldpred2.gz")
SBAYESR_AUG=$(md5_of "${SS_OUT}/augmented_sbayesr.gz")
LDPRED_AUG=$(md5_of "${SS_OUT}/augmented_ldpred2.gz")

echo ">> stage 2: add both benchmarks"
"$WRAPPER" --config "$CONFIG" --steps finalize \
    --sbayesr-benchmark --ldpred2-benchmark \
    -i "$SUMSTAT_DIR"

echo ""
echo "=== after stage 2 ==="
chk "bench_score_sbayesr.gz" "[[ -f '${SS_OUT}/bench_score_sbayesr.gz' ]]"
chk "bench_score_ldpred2.gz" "[[ -f '${SS_OUT}/bench_score_ldpred2.gz' ]]"
chk "sBayesR scores unchanged by benchmark" "[[ '$(md5_of "${SS_OUT}/scores_sbayesr.gz")' == '${SBAYESR_SCORES}' ]]"
chk "LDpred2 scores unchanged by benchmark" "[[ '$(md5_of "${SS_OUT}/scores_ldpred2.gz")' == '${LDPRED_SCORES}' ]]"
[[ $fail -eq 0 ]] || { echo "Stage 2 failed"; exit 1; }

SBAYESR_SCORES=$(md5_of "${SS_OUT}/scores_sbayesr.gz")
LDPRED_SCORES=$(md5_of "${SS_OUT}/scores_ldpred2.gz")
SBAYESR_BENCH=$(md5_of "${SS_OUT}/bench_score_sbayesr.gz")
LDPRED_BENCH=$(md5_of "${SS_OUT}/bench_score_ldpred2.gz")
LDPRED_AUG=$(md5_of "${SS_OUT}/augmented_ldpred2.gz")

echo ">> stage 3: add sBayesR posterior QC"
"$WRAPPER" --config "$CONFIG" --steps finalize \
    --sbayesr-qc \
    -i "$SUMSTAT_DIR"

echo ""
echo "=== after stage 3 ==="
chk "scores_sbayesr_qcd.gz" "[[ -f '${SS_OUT}/scores_sbayesr_qcd.gz' ]]"
chk "sBayesR scores unchanged by QC" "[[ '$(md5_of "${SS_OUT}/scores_sbayesr.gz")' == '${SBAYESR_SCORES}' ]]"
chk "LDpred2 scores unchanged by QC" "[[ '$(md5_of "${SS_OUT}/scores_ldpred2.gz")' == '${LDPRED_SCORES}' ]]"
chk "LDpred2 augmented unchanged by QC" "[[ '$(md5_of "${SS_OUT}/augmented_ldpred2.gz")' == '${LDPRED_AUG}' ]]"
hdr=$(zcat "${SS_OUT}/augmented_sbayesr.gz" | sed -n '1p')
chk "sBayesR augmented gained posterior_qc_pass" "[[ '$hdr' == *posterior_qc_pass* ]]"
[[ $fail -eq 0 ]] || { echo "Stage 3 failed"; exit 1; }

SBAYESR_SCORES=$(md5_of "${SS_OUT}/scores_sbayesr.gz")
SBAYESR_QCD=$(md5_of "${SS_OUT}/scores_sbayesr_qcd.gz")
SBAYESR_AUG=$(md5_of "${SS_OUT}/augmented_sbayesr.gz")
SBAYESR_BENCH=$(md5_of "${SS_OUT}/bench_score_sbayesr.gz")
LDPRED_BENCH=$(md5_of "${SS_OUT}/bench_score_ldpred2.gz")

echo ">> stage 4: force-rerun LDpred2 posteriors only"
"$WRAPPER" --config "$CONFIG" --steps finalize \
    --ldpred2-posteriors \
    --force \
    -i "$SUMSTAT_DIR"

echo ""
echo "=== after stage 4 ==="
chk "LDpred2 scores removed" "[[ ! -f '${SS_OUT}/scores_ldpred2.gz' ]]"
chk "sBayesR scores unchanged" "[[ '$(md5_of "${SS_OUT}/scores_sbayesr.gz")' == '${SBAYESR_SCORES}' ]]"
chk "sBayesR QC scores unchanged" "[[ '$(md5_of "${SS_OUT}/scores_sbayesr_qcd.gz")' == '${SBAYESR_QCD}' ]]"
chk "sBayesR augmented unchanged" "[[ '$(md5_of "${SS_OUT}/augmented_sbayesr.gz")' == '${SBAYESR_AUG}' ]]"
chk "sBayesR bench score unchanged" "[[ '$(md5_of "${SS_OUT}/bench_score_sbayesr.gz")' == '${SBAYESR_BENCH}' ]]"
chk "LDpred2 bench score unchanged" "[[ '$(md5_of "${SS_OUT}/bench_score_ldpred2.gz")' == '${LDPRED_BENCH}' ]]"
chk "LDpred2 augmented still present" "[[ -f '${SS_OUT}/augmented_ldpred2.gz' ]]"

echo ""
if [[ $fail -eq 0 ]]; then
    echo "Product-flag chr22 smoke passed."
else
    echo "Product-flag chr22 smoke failed: ${fail}"
    exit 1
fi

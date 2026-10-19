#!/usr/bin/env bash
# Acceptance: sBayesR posterior QC + dual scores on REAL 1000G chr22 / sumstat_5759.
#
# Asserts:
#   - scores_sbayesr.gz and scores_sbayesr_qcd.gz both present
#   - work/posteriors_mapped_sbayesr_qcd/ and posteriors_qc_sbayesr/summary.tsv
#   - augmented_sbayesr.gz has posterior_qc_pass with 0/1 values
#   - QC'd mapped posterior count < full mapped count (when any flagged)
#
# Interactive in-container (no SLURM). ~10-15 min on chr22.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PGS_DIR="$(dirname "$(dirname "$(dirname "$SCRIPT_DIR")")")"
WRAPPER="${PGS_DIR}/pgscalculator.sh"

DEFAULT_SUMSTAT_DIR="/faststorage/project/ibp_pipeline_cleansumstats/raw_library/sumstat_clean_library/version_1.12.0/sumstat_5759"
SUMSTAT_DIR="${SUMSTAT_DIR:-$DEFAULT_SUMSTAT_DIR}"

OUTDIR="${SCRIPT_DIR}/out_posterior_qc_chr22"
CONFIG="${SCRIPT_DIR}/config.posterior_qc_chr22.yaml"

echo "==================================================================="
echo "Posterior QC dual-score acceptance (chr22)"
echo "  outdir : ${OUTDIR}"
echo "  sumstat: ${SUMSTAT_DIR}"
echo "  config : ${CONFIG}"
echo "==================================================================="

[[ -d "$SUMSTAT_DIR" ]] || { echo "FAIL: SUMSTAT_DIR missing: ${SUMSTAT_DIR}"; exit 1; }
[[ -f "$CONFIG" ]] || { echo "FAIL: config missing: ${CONFIG}"; exit 1; }

rm -rf "$OUTDIR"

echo ">> prep"
"$WRAPPER" --config "$CONFIG" --steps prep --methods sbayesr

echo ">> sumstat,weights,score,finalize"
"$WRAPPER" --config "$CONFIG" --steps sumstat,weights,score,finalize --methods sbayesr -i "$SUMSTAT_DIR"

SS_OUT=$(ls -d "${OUTDIR}"/sumstats/*/ | head -1)
echo "Sumstat output: ${SS_OUT}"

echo ""
echo "==================================================================="
echo "Assertions"
echo "==================================================================="
fail=0
chk() { if eval "$2"; then echo "- [OK] $1"; else echo "- [FAIL] $1"; fail=$((fail+1)); fi; }

chk "scores_sbayesr.gz present"       "[[ -f '${SS_OUT}/scores_sbayesr.gz' ]]"
chk "scores_sbayesr_qcd.gz present"   "[[ -f '${SS_OUT}/scores_sbayesr_qcd.gz' ]]"
chk "augmented_sbayesr.gz present"    "[[ -f '${SS_OUT}/augmented_sbayesr.gz' ]]"
chk "bench_score_sbayesr.gz present"  "[[ -f '${SS_OUT}/bench_score_sbayesr.gz' ]]"
chk "QC'd mapped posteriors dir"      "[[ -d '${SS_OUT}/work/posteriors_mapped_sbayesr_qcd' ]]"
chk "QC summary present"              "[[ -f '${SS_OUT}/work/posteriors_qc_sbayesr/summary.tsv' ]]"
chk "QC table chr22 present"          "[[ -f '${SS_OUT}/work/posteriors_qc_sbayesr/chr22_qc.tsv' ]]"

if [[ -f "${SS_OUT}/augmented_sbayesr.gz" ]]; then
  hdr=$(zcat "${SS_OUT}/augmented_sbayesr.gz" | sed -n '1p')
  chk "augmented header has posterior_qc_pass" "[[ '$hdr' == *posterior_qc_pass* ]]"
  n_pass=$(zcat "${SS_OUT}/augmented_sbayesr.gz" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="posterior_qc_pass") c=i; next} $c=="1"{n++} END{print n+0}')
  n_fail=$(zcat "${SS_OUT}/augmented_sbayesr.gz" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="posterior_qc_pass") c=i; next} $c=="0"{n++} END{print n+0}')
  echo "  posterior_qc_pass=1: ${n_pass}  posterior_qc_pass=0: ${n_fail}"
  chk "at least one posterior_qc_pass=1" "[[ '${n_pass}' -gt 0 ]]"
fi

n_full=0
n_qcd=0
if [[ -f "${SS_OUT}/work/posteriors_mapped/chr22.snpRes" ]]; then
  n_full=$(tail -n +2 "${SS_OUT}/work/posteriors_mapped/chr22.snpRes" | wc -l | awk '{print $1}')
fi
if [[ -f "${SS_OUT}/work/posteriors_mapped_sbayesr_qcd/chr22.snpRes" ]]; then
  n_qcd=$(tail -n +2 "${SS_OUT}/work/posteriors_mapped_sbayesr_qcd/chr22.snpRes" | wc -l | awk '{print $1}')
fi
echo "  mapped variants full=${n_full} qcd=${n_qcd}"
chk "QC'd snpRes non-empty" "[[ '${n_qcd}' -gt 0 ]]"
chk "QC'd count <= full count" "[[ '${n_qcd}' -le '${n_full}' ]]"

if [[ -f "${SS_OUT}/work/posteriors_qc_sbayesr/summary.tsv" ]]; then
  echo "--- QC summary ---"
  cat "${SS_OUT}/work/posteriors_qc_sbayesr/summary.tsv"
fi

# Sample-level correlation between full and QC'd scores (informational)
if [[ -f "${SS_OUT}/scores_sbayesr.gz" && -f "${SS_OUT}/scores_sbayesr_qcd.gz" ]]; then
  if command -v Rscript >/dev/null 2>&1; then
    r=$(Rscript -e '
      a <- read.table("'${SS_OUT}/scores_sbayesr.gz'", header=TRUE, sep="\t", check.names=FALSE)
      b <- read.table("'${SS_OUT}/scores_sbayesr_qcd.gz'", header=TRUE, sep="\t", check.names=FALSE)
      sc <- intersect(c("SCORE_SUM","SCORE1_SUM"), names(a))[1]
      m <- merge(a[,c("IID",sc)], b[,c("IID",sc)], by="IID", suffixes=c(".full",".qcd"))
      cat(sprintf("%.6f", cor(m[[2]], m[[3]], use="complete.obs")))
    ' 2>/dev/null || echo "NA")
    echo "  corr(scores_sbayesr, scores_sbayesr_qcd) = ${r}"
  fi
fi

echo ""
if [[ $fail -gt 0 ]]; then
  echo "POSTERIOR QC ACCEPTANCE: FAILED (${fail})"
  exit 1
fi
echo "POSTERIOR QC ACCEPTANCE: PASSED"

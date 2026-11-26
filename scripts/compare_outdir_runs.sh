#!/usr/bin/env bash
# Compare two pgscalculator outdirs for one sumstat (counts + overlap correlation).
#
# Usage:
#   bash scripts/compare_outdir_runs.sh <outdir_A> <outdir_B> <sumstat_name> [label_A] [label_B]
#
# Example (DBDS):
#   bash compare_outdir_runs.sh \
#     /data/infrastructure/genetics/2026_prs_to_distribute/out_all_2 \
#     /data/infrastructure/genetics/2026_prs_to_distribute/out_all_3 \
#     sumstat_5667 out_all_2 out_all_3
#
# Reports, per method (sbayesr / ldpred2 when files exist):
#   - n individuals (scores_*.gz)
#   - n variants with non-NA postEffect (augmented_*.gz)
#   - median N_VARIANTS from scores (alleles scored per sample)
#   - n overlapping IIDs and Pearson r of SCORE_SUM on the overlap
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <outdir_A> <outdir_B> <sumstat_name> [label_A] [label_B]" >&2
  exit 1
fi

OUT_A="$1"
OUT_B="$2"
SUMSTAT="$3"
LABEL_A="${4:-A}"
LABEL_B="${5:-B}"

DIR_A="${OUT_A}/sumstats/${SUMSTAT}"
DIR_B="${OUT_B}/sumstats/${SUMSTAT}"

[[ -d "$DIR_A" ]] || { echo "Missing: $DIR_A" >&2; exit 1; }
[[ -d "$DIR_B" ]] || { echo "Missing: $DIR_B" >&2; exit 1; }

# Count data rows in a gzipped TSV (skip header).
count_rows() {
  local f="$1"
  [[ -f "$f" ]] || { echo "NA"; return; }
  zcat "$f" | awk 'NR>1{n++} END{print n+0}'
}

# Count augmented rows with non-NA postEffect.
count_post_effect() {
  local f="$1"
  [[ -f "$f" ]] || { echo "NA"; return; }
  zcat "$f" | awk -F'\t' '
    NR==1 {
      for (i=1;i<=NF;i++) if ($i=="postEffect") c=i
      next
    }
    c && $c!="" && $c!="NA" { n++ }
    END { print n+0 }
  '
}

# Median of N_VARIANTS column in scores file.
median_n_variants() {
  local f="$1"
  [[ -f "$f" ]] || { echo "NA"; return; }
  zcat "$f" | awk -F'\t' '
    NR==1 {
      for (i=1;i<=NF;i++) if ($i=="N_VARIANTS") c=i
      next
    }
    c { a[++n] = $c+0 }
    END {
      if (n==0) { print "NA"; exit }
      # insertion sort (n samples is fine for a few thousand)
      for (i=2;i<=n;i++) {
        v=a[i]; j=i-1
        while (j>=1 && a[j]>v) { a[j+1]=a[j]; j-- }
        a[j+1]=v
      }
      if (n%2) print a[(n+1)/2]
      else print (a[n/2]+a[n/2+1])/2
    }
  '
}

# Pearson r of SCORE_SUM for shared IIDs between two scores_*.gz files.
# Prints: n_overlap  pearson_r  n_only_A  n_only_B
corr_overlap() {
  local fa="$1" fb="$2"
  if [[ ! -f "$fa" || ! -f "$fb" ]]; then
    echo "NA NA NA NA"
    return
  fi
  # Stream both files into awk: tag with source (1=A, 2=B)
  {
    zcat "$fa" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="IID"||$i=="#IID")ii=i; if($i=="SCORE_SUM"||$i=="SCORE1_SUM")sc=i} next}
      {print "1",$ii,$sc}'
    zcat "$fb" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="IID"||$i=="#IID")ii=i; if($i=="SCORE_SUM"||$i=="SCORE1_SUM")sc=i} next}
      {print "2",$ii,$sc}'
  } | awk '
    {
      src=$1; iid=$2; val=$3+0
      if (src==1) { a[iid]=val; na++ }
      else        { b[iid]=val; nb++ }
    }
    END {
      n=0; sx=0; sy=0; sxx=0; syy=0; sxy=0
      for (iid in a) {
        if (iid in b) {
          x=a[iid]; y=b[iid]
          n++; sx+=x; sy+=y; sxx+=x*x; syy+=y*y; sxy+=x*y
        }
      }
      only_a = na - n
      only_b = nb - n
      if (n < 2) {
        printf "%d\tNA\t%d\t%d\n", n, only_a, only_b
        exit
      }
      num = n*sxy - sx*sy
      den = sqrt((n*sxx - sx*sx) * (n*syy - sy*sy))
      r = (den==0 ? "NA" : sprintf("%.6f", num/den))
      printf "%d\t%s\t%d\t%d\n", n, r, only_a, only_b
    }
  '
}

echo "==================================================================="
echo "Compare ${LABEL_A} vs ${LABEL_B}  (${SUMSTAT})"
echo "  ${LABEL_A}: ${DIR_A}"
echo "  ${LABEL_B}: ${DIR_B}"
echo "==================================================================="
echo ""

printf "%-12s  %10s %10s %12s %12s %14s %14s\n" \
  "method" "n_ind_A" "n_ind_B" "n_var_aug_A" "n_var_aug_B" "med_NVAR_A" "med_NVAR_B"
printf "%-12s  %10s %10s %12s %12s %14s %14s\n" \
  "------------" "----------" "----------" "------------" "------------" "--------------" "--------------"

for method in sbayesr ldpred2; do
  sa="${DIR_A}/scores_${method}.gz"
  sb="${DIR_B}/scores_${method}.gz"
  aa="${DIR_A}/augmented_${method}.gz"
  ab="${DIR_B}/augmented_${method}.gz"

  if [[ ! -f "$sa" && ! -f "$sb" ]]; then
    continue
  fi

  ni_a=$(count_rows "$sa")
  ni_b=$(count_rows "$sb")
  nv_a=$(count_post_effect "$aa")
  nv_b=$(count_post_effect "$ab")
  med_a=$(median_n_variants "$sa")
  med_b=$(median_n_variants "$sb")

  printf "%-12s  %10s %10s %12s %12s %14s %14s\n" \
    "$method" "$ni_a" "$ni_b" "$nv_a" "$nv_b" "$med_a" "$med_b"
done

# variant_map (shared shape; count all rows)
vma="${DIR_A}/variant_map.gz"
vmb="${DIR_B}/variant_map.gz"
echo ""
echo "variant_map.gz rows (all LD-ref map rows):  ${LABEL_A}=$(count_rows "$vma")  ${LABEL_B}=$(count_rows "$vmb")"

echo ""
echo "Overlap correlation (SCORE_SUM on shared IIDs)"
printf "%-12s  %10s %12s %10s %10s\n" "method" "n_overlap" "pearson_r" "only_A" "only_B"
printf "%-12s  %10s %12s %10s %10s\n" "------------" "----------" "------------" "----------" "----------"

for method in sbayesr ldpred2; do
  sa="${DIR_A}/scores_${method}.gz"
  sb="${DIR_B}/scores_${method}.gz"
  [[ -f "$sa" && -f "$sb" ]] || continue
  read -r n_ov r only_a only_b < <(corr_overlap "$sa" "$sb")
  printf "%-12s  %10s %12s %10s %10s\n" "$method" "$n_ov" "$r" "$only_a" "$only_b"
done

echo ""
echo "Done."

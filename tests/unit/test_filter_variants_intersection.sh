#!/usr/bin/env bash
# filter-variants keeps sumstat ∩ LD reference ∩ genotypes, and the QC list when set.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"
source "${PROJECT_DIR}/bin/lib/steps/filter_variants.sh"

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

rsids_in() {
    awk -F'\t' 'NR > 1 { print $3 }' "$1" | paste -sd, -
}

echo ">> Test filter-variants intersection"

tmpdir=$(mktemp -d)
map="${tmpdir}/variant_map.tsv"
sumstat="${tmpdir}/chr22.tsv"
qc="${tmpdir}/qc_ids.txt"
geno_tsv="${tmpdir}/genotype_variants.tsv"

cat > "$map" <<'EOF'
chr	pos_b37	pos_b38	geno_snpid	geno_a1	geno_a2	ldref_snpid	ldref_a1	ldref_a2	ldref_a2freq
22	100	1100	rsKeep	A	G	rsKeep	A	G	0.8
22	200	1200	NA	NA	NA	rsLdOnly	C	T	0.4
22	300	1300	rsDropQc	A	C	rsDropQc	A	C	0.3
EOF

cat > "$sumstat" <<'EOF'
CHR	POS	RSID	EffectAllele	OtherAllele	B	SE	Z	P	EAF
22	1100	rsKeep	A	G	0.1	0.01	1	0.1	0.2
22	1200	rsLdOnly	C	T	0.2	0.01	1	0.1	0.6
22	1300	rsDropQc	A	C	0.3	0.01	1	0.1	0.7
EOF

echo rsKeep > "$qc"

build_sumstat_map_and_reduce_chr "$map" "$sumstat" "${tmpdir}/map_noqc.tsv" "${tmpdir}/reduced_noqc.tsv" 22 "" "" "" ""
assert_eq "without qc list" "$(rsids_in "${tmpdir}/reduced_noqc.tsv")" "rsKeep,rsDropQc"

build_sumstat_map_and_reduce_chr "$map" "$sumstat" "${tmpdir}/map_qc.tsv" "${tmpdir}/reduced_qc.tsv" 22 "" "" "" "$qc"
assert_eq "with qc list" "$(rsids_in "${tmpdir}/reduced_qc.tsv")" "rsKeep"

cat > "$geno_tsv" <<'EOF'
chr	pos	a1	a2	genotype_id	af	info
22	100	A	G	rsKeep	0.2	0.95
22	300	A	C	rsDropQc	0.7	0.91
EOF
prepare_qc_id_list "$geno_tsv" "${tmpdir}/qc_from_table.txt"
assert_eq "qc table ids" "$(paste -sd, "${tmpdir}/qc_from_table.txt")" "rsKeep,rsDropQc"

build_sumstat_map_and_reduce_chr "$map" "$sumstat" "${tmpdir}/map_table.tsv" "${tmpdir}/reduced_table.tsv" 22 "" "" "" "${tmpdir}/qc_from_table.txt"
assert_eq "qc table keeps genotype matches" "$(rsids_in "${tmpdir}/reduced_table.tsv")" "rsKeep,rsDropQc"

if [[ "$failures" -gt 0 ]]; then
    echo "FAILED ${failures}"
    exit 1
fi
echo "OK"

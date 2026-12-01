#!/usr/bin/env bash
# effectiveN writes column N from Neff, then case/control, then existing N, then the scalar.
# sBayesR reads that N column, not an earlier Neff.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
# shellcheck source=../../bin/lib/common.sh
source "${PROJECT_DIR}/bin/lib/common.sh"
# shellcheck source=../../bin/lib/steps/filter_variants.sh
source "${PROJECT_DIR}/bin/lib/steps/filter_variants.sh"
# shellcheck source=../../bin/lib/steps/calc_posteriors.sh
source "${PROJECT_DIR}/bin/lib/steps/calc_posteriors.sh"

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

n_of() {
    local file="$1" row="$2"
    awk -F'\t' -v row="$row" 'NR==1{for(i=1;i<=NF;i++) if($i=="N") c=i} NR==row{print $c}' "$file"
}

echo ">> Test N source"

tmpdir=$(mktemp -d)
cat > "${tmpdir}/meta.yaml" <<'EOF'
stats_EffectiveN: 74619.7
stats_TotalN: 100000
EOF

# Neff wins over a different existing N and over case/control counts.
cat > "${tmpdir}/neff.tsv" <<'EOF'
RSID	EffectAllele	OtherAllele	EAF	B	SE	P	Neff	CaseN	ControlN	N
rs1	A	G	0.2	0.1	0.01	0.2	48869.82	100	300	11
rs2	C	T	0.3	0.2	0.01	0.3	NA	100	300	11
rs3	A	C	0.4	0.2	0.01	0.3	NA	NA	NA	2500
rs4	G	T	0.4	0.2	0.01	0.3	NA	NA	NA	NA
EOF
add_sample_size "${tmpdir}/neff.tsv" "${tmpdir}/neff_out.tsv" "${tmpdir}/meta.yaml" effectiveN >/dev/null
assert_eq "effectiveN copies Neff" "$(n_of "${tmpdir}/neff_out.tsv" 2)" "48869.82"
assert_eq "effectiveN uses case and control when Neff is missing" "$(n_of "${tmpdir}/neff_out.tsv" 3)" "300"
assert_eq "effectiveN keeps existing N" "$(n_of "${tmpdir}/neff_out.tsv" 4)" "2500"
assert_eq "effectiveN scalar fills a row with no per-variant N" "$(n_of "${tmpdir}/neff_out.tsv" 5)" "74619.7"
assert_eq "effectiveN source counts" "$ADD_SAMPLE_SIZE_SOURCE" "neff=1 case_control=1 existing=1 scalar=1 unfilled=0"

# No Neff column: case/control replaces an existing N.
cat > "${tmpdir}/cc.tsv" <<'EOF'
RSID	EffectAllele	OtherAllele	EAF	B	SE	P	CaseN	ControlN	N
rs1	A	G	0.2	0.1	0.01	0.2	100	300	11
EOF
add_sample_size "${tmpdir}/cc.tsv" "${tmpdir}/cc_out.tsv" "${tmpdir}/meta.yaml" effectiveN >/dev/null
assert_eq "effectiveN case/control overwrites N" "$(n_of "${tmpdir}/cc_out.tsv" 2)" "300"

# Quantitative file: only N, and it is kept. A file with no N gets the scalar.
cat > "${tmpdir}/only_n.tsv" <<'EOF'
RSID	EffectAllele	OtherAllele	EAF	B	SE	P	N
rs1	A	G	0.2	0.1	0.01	0.2	8000
EOF
add_sample_size "${tmpdir}/only_n.tsv" "${tmpdir}/only_n_out.tsv" "${tmpdir}/meta.yaml" effectiveN >/dev/null
assert_eq "effectiveN keeps a lone N column" "$(n_of "${tmpdir}/only_n_out.tsv" 2)" "8000"

cat > "${tmpdir}/none.tsv" <<'EOF'
RSID	EffectAllele	OtherAllele	EAF	B	SE	P
rs1	A	G	0.2	0.1	0.01	0.2
EOF
add_sample_size "${tmpdir}/none.tsv" "${tmpdir}/none_out.tsv" "${tmpdir}/meta.yaml" effectiveN >/dev/null
assert_eq "effectiveN appends N from the scalar" "$(head -1 "${tmpdir}/none_out.tsv")" "RSID	EffectAllele	OtherAllele	EAF	B	SE	P	N"
assert_eq "effectiveN scalar value" "$(n_of "${tmpdir}/none_out.tsv" 2)" "74619.7"

# totalN does not copy Neff and does not replace an existing N.
cat > "${tmpdir}/total.tsv" <<'EOF'
RSID	EffectAllele	OtherAllele	EAF	B	SE	P	Neff	CaseN	ControlN	N
rs1	A	G	0.2	0.1	0.01	0.2	48869.82	100	300	8000
rs2	C	T	0.3	0.2	0.01	0.3	48869.82	100	300	NA
EOF
add_sample_size "${tmpdir}/total.tsv" "${tmpdir}/total_out.tsv" "${tmpdir}/meta.yaml" totalN >/dev/null
assert_eq "totalN keeps existing N" "$(n_of "${tmpdir}/total_out.tsv" 2)" "8000"
assert_eq "totalN fills a blank from stats_TotalN" "$(n_of "${tmpdir}/total_out.tsv" 3)" "100000"

# sBayesR uses N even when Neff is the earlier column.
cat > "${tmpdir}/for_ma.tsv" <<'EOF'
CHR	POS	RSID	EffectAllele	OtherAllele	Neff	EAF	B	SE	P	N	LDREF_SNPID	GENO_ID
22	1100	rsOwn	A	G	111	0.22	0.1	0.01	0.2	8000	rsOwnLd	rsOwn
EOF
format_for_sbayesr "${tmpdir}/for_ma.tsv" "${tmpdir}/chr22_sbayesr.ma" ""
assert_eq "sBayesR reads N not Neff" "$(awk 'NR==2{print $8}' "${tmpdir}/chr22_sbayesr.ma")" "8000"

if [[ "$failures" -gt 0 ]]; then
    echo "FAILED ${failures}"
    exit 1
fi
echo "OK"

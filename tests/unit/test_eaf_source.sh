#!/usr/bin/env bash
# EAF_1KG is dropped. Own EAF is kept. Missing EAF is filled from the LD reference.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"
source "${PROJECT_DIR}/bin/lib/steps/format_sumstat.sh"
source "${PROJECT_DIR}/bin/lib/steps/filter_variants.sh"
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

echo ">> Test EAF source"

tmpdir=$(mktemp -d)

# format-sumstat drops EAF_1KG and keeps a row whose 1000 Genomes frequency is missing.
cat > "${tmpdir}/cleaned.tsv" <<'EOF'
CHR	POS	RSID	EffectAllele	OtherAllele	EAF_1KG	EAF	B	SE	P
22	1100	rsOwn	A	G	0.11	0.22	0.1	0.01	0.2
22	1200	rsMissing	C	T	NA	NA	0.2	0.01	0.3
EOF
gzip -c "${tmpdir}/cleaned.tsv" > "${tmpdir}/cleaned_GRCh38.gz"
mkdir -p "${tmpdir}/formatted"
split_by_chromosome "${tmpdir}/cleaned_GRCh38.gz" "${tmpdir}/formatted"
formatted_header=$(head -1 "${tmpdir}/formatted/chr22.tsv")
assert_eq "format drops EAF_1KG" "$formatted_header" "CHR	POS	RSID	EffectAllele	OtherAllele	EAF	B	SE	P"
assert_eq "format keeps row without 1kg frequency" "$(awk -F'\t' 'NR==3{print $3}' "${tmpdir}/formatted/chr22.tsv")" "rsMissing"

# filter-variants keeps a present EAF and fills a missing one from ldref, without writing EAF_1KG.
cat > "${tmpdir}/variant_map.tsv" <<'EOF'
chr	pos_b37	pos_b38	geno_snpid	geno_a1	geno_a2	ldref_snpid	ldref_a1	ldref_a2	ldref_a2freq
22	100	1100	rsOwn	A	G	rsOwnLd	A	G	0.80
22	200	1200	rsMissing	C	T	rsMissingLd	C	T	0.40
EOF
cat > "${tmpdir}/with_1kg.tsv" <<'EOF'
CHR	POS	RSID	EffectAllele	OtherAllele	EAF_1KG	EAF	B	SE	Z	P
22	1100	rsOwn	A	G	0.11	0.22	0.1	0.01	1	0.2
22	1200	rsMissing	C	T	NA	NA	0.2	0.01	1	0.3
EOF
build_sumstat_map_and_reduce_chr "${tmpdir}/variant_map.tsv" "${tmpdir}/with_1kg.tsv" \
    "${tmpdir}/map.tsv" "${tmpdir}/reduced.tsv" 22 "" "" "" ""
reduced_header=$(head -1 "${tmpdir}/reduced.tsv")
assert_eq "filter header has no EAF_1KG" "$reduced_header" "CHR	POS	RSID	EffectAllele	OtherAllele	EAF	B	SE	Z	P	LDREF_SNPID	GENO_ID"
assert_eq "own EAF kept" "$(awk -F'\t' 'NR==2{print $6}' "${tmpdir}/reduced.tsv")" "0.22"
# Effect allele C matches ldref A1, so the filled frequency is 1 - 0.40.
assert_eq "missing EAF filled from ldref" "$(awk -F'\t' 'NR==3{print $6}' "${tmpdir}/reduced.tsv")" "0.6"

# sBayesR uses EAF even when EAF_1KG is the earlier frequency column.
cat > "${tmpdir}/for_ma.tsv" <<'EOF'
CHR	POS	RSID	EffectAllele	OtherAllele	EAF_1KG	EAF	B	SE	P	N	LDREF_SNPID	GENO_ID
22	1100	rsOwn	A	G	0.11	0.22	0.1	0.01	0.2	1000	rsOwnLd	rsOwn
22	1200	rsMissing	C	T	NA	0.60	0.2	0.01	0.3	1000	rsMissingLd	rsMissing
EOF
format_for_sbayesr "${tmpdir}/for_ma.tsv" "${tmpdir}/chr22_sbayesr.ma" ""
assert_eq "ma keeps both variants" "$(awk 'NR>1{c++} END{print c+0}' "${tmpdir}/chr22_sbayesr.ma")" "2"
assert_eq "ma uses own EAF" "$(awk 'NR==2{print $4}' "${tmpdir}/chr22_sbayesr.ma")" "0.22"
assert_eq "ma uses ldref EAF when 1kg is missing" "$(awk 'NR==3{print $4}' "${tmpdir}/chr22_sbayesr.ma")" "0.60"

if [[ "$failures" -gt 0 ]]; then
    echo "FAILED ${failures}"
    exit 1
fi
echo "OK"

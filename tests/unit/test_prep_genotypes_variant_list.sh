#!/usr/bin/env bash
# prep-genotypes can build chr{N}_pvar_fmt and MAF from a SNP list, without plink genotypes.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/common.sh"
source "${PROJECT_DIR}/bin/lib/steps/prep_genotypes.sh"
source "${PROJECT_DIR}/bin/lib/steps/prep_inclusion_list.sh"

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

assert_file_eq() {
    local label="$1" got="$2" want="$3"
    if diff -u "$want" "$got" > "${tmpdir}/diff.out"; then
        echo "- [OK] ${label}"
    else
        echo "- [FAIL] ${label}"
        cat "${tmpdir}/diff.out"
        failures=$((failures + 1))
    fi
}

echo ">> Test prep genotypes from a variant list"

tmpdir=$(mktemp -d)
outdir="${tmpdir}/out"
list="${tmpdir}/genotype_variants.tsv"
cat > "$list" <<'EOF'
chr	pos	a1	a2	genotype_id	af	info
22	100	A	G	rsKeep	0.200000	0.95
chr22	300	t	c	rsFlip	0.800000	0.91
1	50	A	C	rsOtherChr	0.100000	0.99
22	400	G	A	rsKeep	0.200000	0.90
EOF

export CFG_OUTDIR="$outdir"
export CFG_CHROMOSOMES="22"
export CFG_GENOTYPE_VARIANTS="$list"
export CFG_GENOTYPE_BUILD="GRCh37"
unset CFG_GENODIR CFG_GENOFILE

step_dir=$(get_step_dir "$outdir" "genotypes")
process_variant_list "$list" "$step_dir" "$outdir"
create_combined_snplist "$step_dir"

cat > "${tmpdir}/expect_pvar" <<'EOF'
22:100	A	G	rsKeep
22:300	T	C	rsFlip
22:400	G	A	rsKeep
EOF
cat > "${tmpdir}/expect_snplist" <<'EOF'
rsFlip
rsKeep
EOF
cat > "${tmpdir}/expect_maf" <<'EOF'
GENO_ID	MAF
rsKeep	0.200000
rsFlip	0.200000
EOF

assert_file_eq "chr22 pvar" "${step_dir}/chr22_pvar_fmt" "${tmpdir}/expect_pvar"
assert_file_eq "snplist" "${step_dir}/snplist_sorted" "${tmpdir}/expect_snplist"
assert_file_eq "maf" "${outdir}/prep/references/maf_computed.tsv" "${tmpdir}/expect_maf"
if [[ -f "${step_dir}/chr1_pvar_fmt" ]]; then
    echo "- [FAIL] chr1 pvar should not be written when chromosomes is 22"
    failures=$((failures + 1))
else
    echo "- [OK] chromosome filter"
fi

mkdir -p "${tmpdir}/ldref" "${tmpdir}/ldref_augmented"
cat > "${tmpdir}/ldref_augmented/chr22_ld_augmented.tsv" <<'EOF'
22:100	22:1100	A	G	rsLD
22:999	22:1999	C	T	rsOnlyLd
EOF
map_dir="${tmpdir}/maps"
mkdir -p "$map_dir"
create_chr_variant_map 22 "$step_dir" "${tmpdir}/ldref" "$map_dir" > "${tmpdir}/map.log"
cat > "${tmpdir}/expect_map" <<'EOF'
22	100	1100	rsKeep	A	G	rsLD	A	G
22	999	1999	NA	NA	NA	rsOnlyLd	C	T
EOF
assert_file_eq "variant map join" "${map_dir}/chr22_variant_map" "${tmpdir}/expect_map"

bad_list="${tmpdir}/bad.tsv"
printf 'chr\tpos\ta1\ta2\tgenotype_id\taf\tinfo\n22\t1\tA\tG\trsBad\t1.2\t0.9\n' > "$bad_list"
if process_variant_list "$bad_list" "${tmpdir}/bad_step" "${tmpdir}/bad_out" > "${tmpdir}/bad.log" 2>&1; then
    echo "- [FAIL] af outside 0-1 should fail"
    failures=$((failures + 1))
else
    echo "- [OK] af outside 0-1 fails"
fi

missing_list="${tmpdir}/missing_col.tsv"
printf 'chr\tpos\ta1\ta2\tgenotype_id\tinfo\n22\t1\tA\tG\trsX\t0.9\n' > "$missing_list"
if process_variant_list "$missing_list" "${tmpdir}/miss_step" "${tmpdir}/miss_out" > "${tmpdir}/miss.log" 2>&1; then
    echo "- [FAIL] missing af column should fail"
    failures=$((failures + 1))
else
    echo "- [OK] missing af column fails"
fi

if [[ "$failures" -gt 0 ]]; then
    echo "${failures} failure(s)"
    exit 1
fi
echo "All variant-list prep checks passed"

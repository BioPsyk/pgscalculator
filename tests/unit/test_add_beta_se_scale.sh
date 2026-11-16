#!/usr/bin/env bash
# Missing B/SE stay linear for sBayesR. LDpred2 case-control uses log-odds scale 2.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
source "${PROJECT_DIR}/bin/lib/steps/filter_variants.sh"

tmpdir=$(mktemp -d)
failures=0
cleanup() { rm -rf "$tmpdir"; }
trap cleanup EXIT

assert_eq() {
    local label="$1"
    local got="$2"
    local want="$3"
    if [[ "$got" != "$want" ]]; then
        echo "- [FAIL] ${label}: got '${got}', want '${want}'"
        failures=$((failures + 1))
    else
        echo "- [OK] ${label}"
    fi
}

meta="${tmpdir}/meta.yaml"

printf 'stats_TraitType: case-control\n' > "$meta"
assert_eq "ldpred2 case-control" "$(beta_se_scale_for_method ldpred2 "$meta")" "2"
assert_eq "sbayesr case-control" "$(beta_se_scale_for_method sbayesr "$meta")" "1"

printf 'stats_TraitType: quantitative\n' > "$meta"
assert_eq "ldpred2 quantitative" "$(beta_se_scale_for_method ldpred2 "$meta")" "1"

printf 'stats_TraitType: "binary"\n' > "$meta"
assert_eq "quoted binary" "$(beta_se_scale_for_method ldpred2 "$meta")" "2"

printf 'stats_TraitType: logistic\n' > "$meta"
assert_eq "logistic alias" "$(beta_se_scale_for_method ldpred2 "$meta")" "2"

printf 'stats_TraitType: Case-Control\n' > "$meta"
assert_eq "case insensitive" "$(beta_se_scale_for_method ldpred2 "$meta")" "2"

printf 'stats_TraitType: other\n' > "$meta"
assert_eq "unrecognised other" "$(beta_se_scale_for_method ldpred2 "$meta")" "1"

assert_eq "missing metadata" "$(beta_se_scale_for_method ldpred2 "${tmpdir}/nope.yaml")" "1"

# Z-only row, a row that already has B and SE, and a row with B but no SE.
# The last one must keep SE = |B/Z| on both scales.
cat > "${tmpdir}/in.tsv" <<'EOF'
Z	N	EAF	B	SE
0.15	13688	0.658		
-0.24	10000	0.2	0.01	0.005
2	1000	0.3	0.04	
EOF

add_beta_se "${tmpdir}/in.tsv" "${tmpdir}/linear.tsv" 1
add_beta_se "${tmpdir}/in.tsv" "${tmpdir}/odds.tsv" 2

awk -F'\t' -v lin="${tmpdir}/linear.tsv" -v odds="${tmpdir}/odds.tsv" '
    function abs(x) { return x < 0 ? -x : x }
    NR == FNR {
        if (FNR == 1) next
        lb[++n] = $4
        ls[n] = $5
        next
    }
    FNR == 1 { next }
    {
        i++
        b = $4 + 0
        se = $5 + 0
        if (i == 1) {
            z = 0.15; n_obs = 13688; eaf = 0.658
            expect = 1 / sqrt(2 * eaf * (1 - eaf) * (n_obs + z * z))
            # Printed with awk OFMT (%.6g), so compare at that precision.
            if (abs((ls[1] + 0) - expect) > 1e-6) { print "linear SE"; err++ }
            if (abs((lb[1] + 0) - z * expect) > 1e-6) { print "linear B"; err++ }
            if (abs(se - 2 * (ls[1] + 0)) > 1e-6) { print "odds SE not 2x"; err++ }
            if (abs(b - 2 * (lb[1] + 0)) > 1e-6) { print "odds B not 2x"; err++ }
            sd_ref = sqrt(2 * eaf * (1 - eaf))
            sd_ss = 2 / sqrt(n_obs * se * se + b * b)
            if (abs(sd_ss - sd_ref) > 1e-5) { print "allelic SD mismatch " sd_ss " vs " sd_ref; err++ }
        } else if (i == 2) {
            if (abs((ls[2] + 0) - 0.005) > 1e-12 || abs(se - 0.005) > 1e-12) { print "existing SE changed"; err++ }
            if (abs((lb[2] + 0) - 0.01) > 1e-12 || abs(b - 0.01) > 1e-12) { print "existing B changed"; err++ }
        } else if (i == 3) {
            if (abs((ls[3] + 0) - 0.02) > 1e-12 || abs(se - 0.02) > 1e-12) { print "B/Z SE overwritten"; err++ }
            if (abs((lb[3] + 0) - 0.04) > 1e-12 || abs(b - 0.04) > 1e-12) { print "existing B overwritten"; err++ }
        }
    }
    END { if (err) exit 1 }
' "${tmpdir}/linear.tsv" "${tmpdir}/odds.tsv"
echo "- [OK] derivation scale"

if [[ "$failures" -ne 0 ]]; then
    echo ">> ${failures} failure(s)"
    exit 1
fi
echo ">> Test add_beta_se scale passed"

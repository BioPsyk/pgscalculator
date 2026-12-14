% General Design

## Purpose
Define the required behavior for variant ID mapping so that sumstat, LD reference, and genotype
identifiers are linked unambiguously and conversions never rely on RSIDs alone.

## Canonical mapfile schema
Single shared `chr` with **dual position columns** for build support, plus per-source SNP IDs and allele columns:
- `chr`, `pos_b37`, `pos_b38`
- `sumstat_snpid`, `sumstat_effectallele`, `sumstat_otherallele`
- `geno_snpid`, `geno_a1`, `geno_a2`
- `ldref_snpid`, `ldref_a1`, `ldref_a2`

Notes:
- No compound `chrpos` field is required.
- No sorting requirement is imposed for runtime use.
- The mapfile may include non-key frequency columns used for EAF filling/auditing.
- Both `pos_b37` and `pos_b38` are always populated from liftover reference files during prep.
- The prep mapfile contains **all** LD reference variants that could be lifted over; genotype columns are `NA` where no genotype match, and sumstat columns are `NA` where no sumstat match (per-sumstat step).
- `filter-variants` does not train on a row whose genotype id or genotype alleles are missing. The training set is the sumstat ∩ that method's LD reference ∩ the genotype panel.

## Genome build handling

### Config options

```yaml
# Genome build of the genotype files (default: GRCh37)
genotype_build: GRCh37  # or GRCh38

# Liftover reference file (required if genotype_build: GRCh38)
# This file provides chr:pos mapping between GRCh38 and GRCh37, derived from dbSNP/cleansumstats
liftover_reference: /path/to/references/liftover/dbsnp_cleansumstat_reference_GRCh38_GRCh37.txt.gz
```

### Liftover reference file

The liftover reference is derived from the cleansumstats pipeline (dbSNP-based) and stored in
`references/liftover/`. This file provides chr:pos mapping between builds for all known variants.

**File locations:**
```
references/liftover/dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz  # sorted on col1 (b37)
references/liftover/dbsnp_cleansumstat_reference_GRCh38_GRCh37.txt.gz  # sorted on col1 (b38)
```

**Format (space-delimited, sorted on column 1 with `LC_ALL=C`):**

For `dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz` (b37 → b38):
```
10:1045940 10:1000000 rs1831596373 A C
...
```
- Column 1: `chr:pos_b37` (sort key)
- Column 2: `chr:pos_b38`

For `dbsnp_cleansumstat_reference_GRCh38_GRCh37.txt.gz` (b38 → b37):
```
10:1000000 10:1045940 rs1831596373 A C
...
```
- Column 1: `chr:pos_b38` (sort key)
- Column 2: `chr:pos_b37`

**Common columns (both files):**
1. `chr:pos` of source build - **sort key**
2. `chr:pos` of target build
3. `rsid` - dbSNP RSID (matches sumstat RSIDs)
4. `a1` - Allele 1
5. `a2` - Allele 2 (may contain multiple alleles, e.g., "C,G")

**Note:** Each file is pre-sorted on column 1 using `LC_ALL=C sort`, enabling
efficient `join` operations with genotype positions in the corresponding build.

### Build assumptions
- **LD reference**: Always GRCh37 (sbayesR ukb_10k_hm3 is GRCh37).
- **Sumstats**: Both builds available via cleansumstats (`cleaned_GRCh37.gz`, `cleaned_GRCh38.gz`).
- **Genotypes**: Configurable via `genotype_build` (default: GRCh37).
- **Liftover reference**: Used to pre-compute augmented LD reference with both positions.

### Pre-computed augmented LD reference (optimization)

To avoid redundant liftover operations, we pre-compute an augmented LD reference that
contains both `pos_b37` and `pos_b38` for all LD reference variants. This augmentation
is performed as part of `--steps prep` (specifically within `prep-ldref`) and is cached
for reuse across subsequent runs.

**Augmentation within `prep-ldref`** (runs once, cached)

**IMPORTANT: Efficiency considerations**
- The liftover reference files are already sorted on column 1 using `LC_ALL=C sort`.
- Do NOT re-sort the liftover file - use it directly with `join`.
- Do NOT process chromosomes separately - this would require 22 scans of the huge liftover file.
- Instead: concatenate all LD ref variants across chromosomes, join once, then split results.

```bash
# Step 1: Concatenate all LD reference files and sort on chr:pos_b37
for chr in $(seq 1 22); do
  cat prep/ldref/chr${chr}_ld_rsids
done | LC_ALL=C sort -k1,1 > prep/ldref/all_ld_rsids_sorted.tsv

# Step 2: Join with pre-sorted liftover file (single pass!)
# Input: all LD ref positions (sorted on chr:pos_b37)
# Liftover: chr:pos_b37, chr:pos_b38, rsid, a1, a2 (pre-sorted on col1, space-separated)
# Output: Augmented LD reference with both positions
# Note: join uses whitespace as default separator - no need for tr

LC_ALL=C join \
  prep/ldref/all_ld_rsids_sorted.tsv \
  <(zcat dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz) \
  > prep/ldref_augmented/all_ld_augmented.tsv

# Step 3: Split by chromosome
awk -F'\t' '{
  chr = $1; sub(/:.*/, "", chr)
  print >> "prep/ldref_augmented/chr" chr "_ld_augmented.tsv"
}' prep/ldref_augmented/all_ld_augmented.tsv

# Output columns: chr:pos_b37, ldref_a1, ldref_a2, ldref_rsid, chr:pos_b38, liftover_rsid, liftover_a1, liftover_a2
```

**Key insight**: By concatenating all LD ref variants first, we only scan the liftover file ONCE
instead of 22 times. This is critical for performance since the liftover file is ~900M lines.

**Output location:**
```
prep/ldref_augmented/chr{N}_ld_augmented.tsv
```

**Augmented LD reference schema:**
- `chr:pos_b37` - Original LD reference position (GRCh37)
- `chr:pos_b38` - Lifted position (GRCh38) from liftover reference
- `rsid` - dbSNP RSID
- `a1`, `a2` - Alleles

**Benefits:**
- One-time computation per LD reference (not per genotype dataset)
- Prep step just joins genotypes against pre-augmented LD reference
- No liftover join needed during per-genotype prep
- Sumstat matching uses `pos_b38` directly from pre-computed map

### Matching strategy by genotype build

| Genotype build | Prep matching key | pos_b37 source | pos_b38 source |
|----------------|-------------------|----------------|----------------|
| **GRCh37** (default) | chr:pos_b37 + alleles | augmented LD ref | augmented LD ref |
| **GRCh38** | chr:pos_b38 + alleles | augmented LD ref | augmented LD ref |

**Note:** Both position columns always come from the pre-augmented LD reference.
The liftover join is done once during `prep-ldref` (part of `--steps prep`), cached for reuse.

**Key insight**: By pre-augmenting the LD reference with both positions, the per-genotype prep
step only needs a simple join - no liftover processing required during the main workflow.

### Implementation details

**When running `--steps prep`:**

1. **prep-ldref** (includes augmentation):
   - Extract positions and RSIDs from LD reference (always GRCh37).
   - Join with liftover file (`dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz`) to add `pos_b38`.
   - Output: `prep/ldref_augmented/chr{N}_ld_augmented.tsv` with both positions.
   - **Cached**: If augmented files already exist, skip the liftover join.

2. **prep-genotypes**: Extract positions from genotypes as-is (in their native build).
   - Output: `chr:pos`, `a1`, `a2`, `variant_id` per chromosome.

3. **prep-inclusion-list** (now simplified):
   - If `genotype_build == GRCh37`:
     - Match genotypes ↔ augmented LD ref by **chr:pos_b37 + alleles**.
   - If `genotype_build == GRCh38`:
     - Match genotypes ↔ augmented LD ref by **chr:pos_b38 + alleles**.
   - Both `pos_b37` and `pos_b38` come from the pre-augmented LD ref.
   - **All** augmented LD ref variants are kept in the prep map (left join from LD ref); genotype columns are `NA` where no genotype match.
   - That prep map is not the training set. `filter-variants` drops a row with no genotype id or no genotype alleles.
   - No liftover join needed during this step.

4. **format-sumstat**: Simplified - just split `cleaned_GRCh38.gz` by chromosome.
   - No coordinate mapping needed since variant_map has both positions.

5. **filter-variants**: Match sumstat to variant_map using `pos_b38` (sumstat native coordinates).
   - Both `pos_b37` and `pos_b38` are already populated from prep step.
   - No coordinate conversion needed - direct matching on GRCh38.
   - A map row with a missing genotype id or missing genotype alleles is not indexed. Training is the sumstat ∩ that method's LD reference ∩ the genotype panel.

6. **calc-score**: Uses `geno_snpid` which is build-independent.

### Augmented LD reference join strategy (within prep-ldref)

The augmentation (performed once during `--steps prep`) uses efficient unix `join` with
`LC_ALL=C` for fast matching. The liftover reference `dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz`
is pre-sorted on column 1 (`chr:pos_b37`).

**Conceptual workflow:**
```bash
# For each chromosome, join LD ref (b37) with liftover to add b38 positions
for chr in {1..22}; do
  # LD ref format: chr:pos_b37, a1, a2, rsid (already sorted or sort here)
  # Liftover format: chr:pos_b37, chr:pos_b38, rsid, a1, a2 (pre-sorted on col1)
  
  LC_ALL=C join -1 1 -2 1 \
    <(LC_ALL=C sort -k1,1 ldref/chr${chr}_ld_rsids.tsv) \
    <(zcat dbsnp_cleansumstat_reference_GRCh37_GRCh38.txt.gz | grep "^${chr}:" | tr ' ' '\t') \
    > ldref_augmented/chr${chr}_ld_augmented.tsv
done

# Output: chr:pos_b37, ldref_a1, ldref_a2, rsid, chr:pos_b38, liftover_rsid, liftover_a1, liftover_a2
```

### Genotype ↔ Augmented LD ref matching (prep-inclusion-list)

The prep mapfile must retain **all** augmented LD ref rows (left join from LD ref). Use a join that keeps every augmented LD ref variant and sets genotype columns to `NA` where no genotype match. `filter-variants` later requires a genotype id, so those `NA` rows are not trained.

**For GRCh37 genotypes:**
```bash
# Match on chr:pos_b37 (column 1 in both files)
LC_ALL=C join -1 1 -2 1 \
  <(LC_ALL=C sort -k1,1 genotypes_b37.tsv) \
  <(LC_ALL=C sort -k1,1 ldref_augmented/chr${chr}_ld_augmented.tsv) \
  > variant_map_chr${chr}.tsv
```

**For GRCh38 genotypes:**
```bash
# Match on chr:pos_b38 (column 1 in genotypes, column 5 in augmented LD ref)
# Need to re-key augmented LD ref on pos_b38 for join
LC_ALL=C join -1 1 -2 1 \
  <(LC_ALL=C sort -k1,1 genotypes_b38.tsv) \
  <(awk -F'\t' '{print $5, $0}' ldref_augmented/chr${chr}_ld_augmented.tsv | LC_ALL=C sort -k1,1) \
  > variant_map_chr${chr}.tsv
```

**Allele matching considerations:**
- After position join, verify alleles match (with strand flip support).
- The liftover reference `a2` column may contain multiple alleles (e.g., "C,G");
  match if genotype allele is any of the listed alleles.

### Fallback behavior

If `genotype_build: GRCh38` is set but liftover_reference is not provided or file is missing:
1. Log an error: "liftover_reference required when genotype_build is GRCh38".
2. Exit with non-zero status.

If liftover produces few matches (e.g., <10% of genotype variants):
1. Log a warning about low liftover rate.
2. Continue processing with matched variants.

## Filtering order (planned)
1) **prep** (`--steps prep`) builds base mapfiles from **all** LD reference variants that could be lifted over (augmented LD ref),
   including LD reference EAF (`ldref_a2freq`) and both position columns (`pos_b37`, `pos_b38`).
   - `prep-ldref` creates augmented LD reference with both positions (via liftover, cached).
   - `prep-genotypes` extracts genotype positions in their native build.
   - `prep-inclusion-list` joins genotypes onto augmented LD ref (left join from LD ref); genotype columns are `NA` where no match.
   - **All** augmented LD ref variants are kept in the mapfile.
   - Write **chromosome-specific mapfiles** only (e.g., `prep/variant_map/chrN.tsv`) for parallel use.
   - Do **not** create a combined prep mapfile during processing.
2) **sumstat** attaches `sumstat_*` columns via `chr/pos_b38 + alleles` into **chromosome-specific**
   sumstat mapfiles (using the prep `prep/variant_map/chrN.tsv` files).
3) **filter-variants** reduces to the training set: sumstat ∩ that method's LD reference ∩ the genotype panel.
   A map row with no genotype id is not indexed. The posterior-input sumstat has the matched row count, not the full LD-reference union. Missing `EAF`
   is filled from `ldref_a2freq` during this reduction (allele-aware, no `EAF_1KG`).
4) **filter-variants** applies `filters.inclusion_list` when a list file exists. `qc`, `gt`, `ss`, and `ld` are all optional. A key that is omitted, `false`, or a path that is not a file is skipped, so a job can run with no external variant-filter file.
   - `qc` is applied while the map is indexed, on the panel genotype id.
   - `gt`, `ss`, and `ld` are applied to each matched sumstat row, in that order: genotype id, sumstat id, LD-reference id.
5) **filter-variants** runs the following sub-steps:
   - Ensure N is present (from sumstat or metadata fallback).
   - Filter bad values (pass1) before derivations:
     - Missing/NA or zero `B` (beta).
     - Missing/NA or zero `SE`.
     - Missing/NA `EAF` or boundary `EAF` (0 or 1).
   - Derive B/SE as needed (`add_beta_se`).
   - **Save `chr*_matched.tsv`** (post-derivation, pre-QC-filter) for finalize reuse. The matched files include derived SE and have the "0" column stripped. This avoids re-joining the full formatted sumstat during finalize.
   - Filter bad values (pass2) after derivations:
     - Missing/NA or zero `B` (beta).
     - Missing/NA or zero `SE`.

## Build workflow
### Prep step (`--steps prep`, sumstat-agnostic)
1) `prep-ldref`: Create augmented LD reference with both `pos_b37` and `pos_b38`.
   - Joins LD ref (b37) with liftover file to add `pos_b38`.
   - Cached: if augmented files exist, skip liftover join.
2) `prep-genotypes`: Extract positions from genotypes in their native build.
3) `prep-inclusion-list`: Build per-chromosome mapfiles from **all** augmented LD ref variants (left join from LD ref).
   - Match by `pos_b37` (if genotype_build=GRCh37) or `pos_b38` (if genotype_build=GRCh38); genotype columns `NA` where no match.
   - Both `pos_b37` and `pos_b38` come from augmented LD ref.
4) Populate geno/ldref columns, dual positions, and LD reference EAF (`ldref_a2freq`).
5) **Compute MAF from genotypes** (`compute_maf_from_genotypes`): Run plink2 `--freq` per chromosome on genotype-matched variants. Output: `prep/references/maf_computed.tsv` (GENO_ID, MAF). This runs once during prep (not per sumstat) and provides genotype-based MAF for the augmented sumstat and benchmark steps.
3) No sumstat columns are added at prep, and no combined prep mapfile is required.
4) The prep step should support **per-chromosome parallelism** when creating the
   base mapfiles, using **SLURM arrays** (config: `slurm.prep.max_parallel`).
5) Always derive SNP inclusion lists from the mapfile:
   - Use the prep mapfile when the prep step needs an inclusion list.
   - Use the sumstat-annotated mapfile when the sumstat step needs an inclusion list.
   - It is acceptable to derive a union inclusion list that contains all three sources, which
     can be useful for building the posterior-calculation input.
6) Timing/logging: each step logs start + completion with elapsed time, and the overall
   pipeline logs a total elapsed time.

### Format-sumstat step (simplified with dual-position variant_map)

Since the variant_map now contains both `pos_b37` and `pos_b38` (populated via liftover references
during prep), the sumstat can be matched directly using its native GRCh38 coordinates.

1. Read `cleaned_GRCh38.gz` directly (no need to paste with `cleaned_GRCh37.gz`).
2. In a single awk pass:
   - Split output by chromosome into per-chromosome files (`formatted/chrN.tsv`).
3. Output: Per-chromosome sumstat files ready for parallel processing.

**Note:** The `cleaned_GRCh37.gz` file is no longer needed for coordinate mapping since the
variant_map provides both positions. This simplifies processing and saves time.

### Sumstat step (sumstat-specific)
All sumstat processing steps should support **per-chromosome parallelism**.
Each chromosome process should only load its corresponding `prep/variant_map/chrN.tsv`.

1) Create sumstat-specific per-chromosome mapfiles.
2) Attach `sumstat_*` columns using `chr/pos_b38 + alleles` to match against the variant_map.
   - Sumstat uses native GRCh38 coordinates; variant_map has `pos_b38` from prep.
3) Fill missing sumstat `EAF` from mapfile `ldref_a2freq` when needed (allele-aware).
4) The prep mapfile still holds every liftover LD-reference variant. Training does not. `filter-variants` indexes only rows with a genotype id, so a variant with no panel match is not trained. Sumstat columns are `NA` where a kept row has no sumstat match.
5) Apply **user-provided variant inclusion lists** (optional):
   - `filters.inclusion_list` has four keys: `qc` and `gt` (panel genotype id), `ss` (sumstat id), and `ld` (LD-reference id). These lists are not the genotype panel.
   - `qc` is applied while the map is indexed. `gt`, `ss`, and `ld` are applied afterwards, in that order, to the matched sumstat rows.
   - A missing list file is skipped. Omit a key, or set it to `false`, to leave that filter off.

## Runtime usage (ID conversions)
All downstream conversions use the mapfile directly (no chr/pos matching at this stage):
- Before posterior calc: `sumstat_snpid` -> `ldref_snpid`
- After posterior calc: `ldref_snpid` -> `geno_snpid`

## Scoring (no separate inclusion list)
There is **no separate inclusion list for scoring**. Only variants that were sent to the posterior step (filtered sumstat matched to the mapfile) are in the posteriors file; those variants are already restricted to genotype-matched mapfile rows. The score step uses the **posteriors file** to obtain variant IDs for plink `--extract` and `--score`. No prep-derived inclusion list is required for scoring.

## EAF handling (current behavior)
- LD reference EAF is extracted in `prep-ldref` into `prep/references/ldref_eaf.tsv`
  (`RSID`, `A1`, `A2`, `A2Freq`) from the `.info` files.
- In `filter-variants`, `force_eaf` fills missing `EAF` in the sumstat:
  - Priority: sumstat `EAF` (if present) -> `ldref_eaf` (preferred). `EAF_1KG` is
    explicitly **not** used.
  - Mapping to `ldref_eaf` is by **RSID**, with allele alignment:
    - If sumstat effect allele matches LD `A2`, use `A2Freq`.
    - If it matches LD `A1`, use `1 - A2Freq`.
    - Otherwise, use `A2Freq` as-is.
- Filtering uses `EAF` in `filter_bad_values` to drop missing values and boundaries (0/1),
  and `EAF` is also used for deriving `B`/`SE` when needed.

## EAF handling (mapfile fit)
Source ideas consistent with the mapfile plan:
- Keep the authoritative EAF values in the sumstat file, but use the mapfile to route
  `sumstat_snpid` -> `ldref_snpid` for any fallback fill from LD reference.
- Store LD reference EAF (`ldref_a2freq`) in the **prep mapfile** so the sumstat step can
  fill `EAF` while it reduces to mapfile variants. This avoids any dependence on `EAF_1KG`.
- Keep LD_EAF in output mapfile.

## MAF handling (v2 design)

### Genotype-based MAF (computed in prep)

MAF for the augmented sumstat is written once during `--steps prep` to
`prep/references/maf_computed.tsv` (`GENO_ID`, `MAF`) and reused across sumstat runs.
When the genotype panel comes from plink files, prep runs plink2 `--freq` per chromosome
on variants in the variant map. When `genotype_variants` is set, the same file is filled
from that table's `af` column as `min(af, 1-af)`, and plink `--freq` is not run.
The models still train on the LD-reference frequency and the sumstat EAF.

**Rationale for removing user-provided MAF files:**

In v1, the pipeline accepted an optional user-provided `maf_file` (and `info_file`) as
reference files for filtering. This created several problems:

1. **Redundancy:** When the cohort genotypes are on this machine, MAF comes from plink `--freq`. When they are not, `genotype_variants` supplies `af`. `filter-variants` and the benchmark do not read a user MAF file.
2. **Consistency:** The benchmark step already computes MAF on-the-fly via plink2 `--maf`.
   By computing MAF once in prep, all downstream consumers (augmented sumstat, benchmark)
   use the same genotype-derived values.
3. **What the steps use:** `filter-variants` does not read `references.maf_file`, `references.info_file`, `filters.maf_threshold`, or `filters.info_threshold`. Benchmark MAF filtering is `benchmark.maf_threshold` (plink2 `--maf`). The augmented sumstat reports the prep MAF.
4. **EAF vs MAF:** EAF (effect allele frequency) from the sumstat or LD reference is used
   for statistical derivations (B/SE from Z/N/EAF). MAF (minor allele frequency) is a
   separate concept used for QC and reporting. Computing MAF from genotypes keeps these
   concerns separated.

The same rationale applies to the `info_file` config: INFO scores are properties of the
genotype imputation and are not needed when working with directly genotyped variants or
when the user provides explicit variant inclusion lists.

When `genotype_variants` is set, `maf_computed.tsv` comes from that file's `af` column (`min(af, 1-af)`) instead of plink `--freq`. The models still train on the LD-reference frequency and the sumstat EAF. How this panel differs from `filters.inclusion_list` is in the README section "Variant lists".

### MAF sources by use case

| Use case | Source | Location |
|----------|--------|----------|
| **augmented_<method>.gz MAF column** | Prep MAF (plink `--freq`, or `min(af, 1-af)` from `genotype_variants`) | `prep/references/maf_computed.tsv` |
| **augmented_<method>.gz MAF fallback** | LD reference EAF | `prep/references/ldref_eaf.tsv` |
| **Benchmark MAF filter** | plink2 `--maf` on genotypes (on-the-fly) | `benchmark.maf_threshold` config |
| **EAF for B/SE derivation** | Sumstat EAF or LD reference EAF | `filter-variants` step |

### Variant filtering (v2)

Variant filtering in v2 uses only:
- **ID-based inclusion lists** (`filters.inclusion_list.qc/gt/ss/ld`): optional per-sumstat
  id filters, applied during `filter-variants`. These lists are not the genotype panel.
  `qc` is applied while the map is indexed. `gt`, `ss`, and `ld` follow, in that order.
  A missing file is skipped, so a job can run with no external variant-filter file.
  See the README section "Variant lists".
- **Quality filters** (`filter_bad_values`): removes variants with missing/zero B, SE, or
  boundary EAF values.
- **Benchmark MAF threshold** (`benchmark.maf_threshold`): applied only during the benchmark
  step via plink2 `--maf`.

There are no user-configurable `maf_threshold` or `info_threshold` filters on the main
pipeline path. Users who need MAF/INFO filtering should prepare their inclusion lists
accordingly.

## Posterior methods (v2.2: sBayesR and LDpred2)

v2.2 adds a second posterior method alongside sBayesR. Users select the **active set**
per submission via `methods:` in config or `--methods` on the CLI (`sbayesr`,
`ldpred2`, or both). Omitted `methods:` defaults to sBayesR-only.

### Parallel reference tracks

| Track | Prep | Per-sumstat filter dir | Weights step | Mapped posteriors dir |
|-------|------|------------------------|--------------|------------------------|
| sBayesR | `prep-ldref`, `prep-inclusion-list` | `work/filtered_sbayesr/` (legacy: `work/filtered/`) | `calc-posteriors` + `format-posteriors` (+ optional `qc-posteriors-sbayesr`) | `work/posteriors_mapped/` |
| LDpred2 | `prep-ldref-ldpred2`, `prep-inclusion-list-ldpred2` | `work/filtered_ldpred2/` | `calc-ldpred2` + `format-posteriors` (single genome-wide job; optional `qc-posteriors-ldpred2`) | `work/posteriors_mapped_ldpred2/` |

#### sBayesR posterior QC and dual scores (opt-in)

When `sbayesr.posterior_qc.enabled: true`, after `format-posteriors` the pipeline runs
`qc-posteriors-sbayesr` and produces a second scoring branch:

1. **Variant QC** on mapped sBayesR posteriors: flag SNPs with
   `|Effect| > factor · |B|` (default `factor: 5`, from the matched sumstat beta).
   Original `work/posteriors_mapped/` is left unchanged; kept variants are written to
   `work/posteriors_mapped_sbayesr_qcd/`. Per-chr QC tables and a summary live under
   `work/posteriors_qc_sbayesr/`.
2. **Dual scoring (approach A):** two separate `calc-score` runs — one on full mapped
   posteriors → `work/scores/` / `scores_sbayesr.gz`, one on QC'd posteriors →
   `work/scores_sbayesr_qcd/` / `scores_sbayesr_qcd.gz`. Same chrom-parallel pattern as
   existing method scores (safer than a multi-column single plink pass).
3. **`augmented_sbayesr.gz`** gains column `posterior_qc_pass` (`1` kept, `0` flagged,
   `NA` if the variant had no posterior).

Default is `enabled: false` (bit-identical to runs without QC). LDpred2 has the same
opt-in branch: `ldpred2.posterior_qc.enabled` or `--ldpred2-qc` runs `qc-posteriors-ldpred2`
with the same `|Effect| > factor · |B|` rule, writes `work/posteriors_mapped_ldpred2_qcd/`
and `scores_ldpred2_qcd.gz`, and adds `posterior_qc_pass` to `augmented_ldpred2.gz` when
those tables exist. Names stay method-explicit. There are no `scores.gz` aliases.

There are **no** back-compat symlinks `scores.gz` / `bench_score.gz` /
`augmented_sumstat.gz` — use the per-method filenames directly.

LDpred2 prep steps are **opt-in**: they run when `ldpred2.ld_dir` is set. The user-facing
`variant_map.gz` remains the sBayesR-shaped map; LDpred2-specific mapping is in
`prep/variant_map_ldpred2.tsv`.

### Incremental / sequential runs

The driver treats `methods:` as which jobs to **submit now**, not which prior outputs to
delete. Per-method `.completed` markers live under each method's `work/` subdirectory.

`finalize-output` is **discovery-driven and method-aware**: it produces one
self-contained `augmented_<method>.gz` for each method that has non-empty mapped
posteriors (`work/posteriors_mapped_<method>/` or `posteriors_mapped/` for sBayesR) on
disk, and re-runs whenever a discovered method is still missing its augmented file —
even if a previous method already wrote the single `details/.completed` marker. This
allows Day-1 (sBayesR) and Day-2 (LDpred2) runs in the same `outdir` without re-running
or disturbing sBayesR: `scores_sbayesr.gz` and `augmented_sbayesr.gz` stay byte-identical.

A Day-2 run that adds a new method must include the **`sumstat`** group so
`filter-variants` builds that method's `work/filtered_<method>/` (each method's LD-ref
variant set differs); `format-sumstat` is method-agnostic and is skipped as already
complete. See `README.md` §Incremental runs.

### Per-method failure isolation

### Allelic SD, sample size, and LDpred2-auto chains

Before sBayesR and before the LDpred2 model, variants whose summary-statistic allelic SD disagrees with the LD-reference frequency are counted with the LDpred2 rules. At 20% or more, that method stops and does not fit. The tested count, outlier count, and fraction are written to `details/allelic_sd_sbayesr.log` and `details/allelic_sd_ldpred2.log`. A smaller fraction is only recorded.

When `whichn` is `effectiveN`, `filter-variants` writes column `N` from the first positive per-variant source: `Neff`, otherwise `4·CaseN·ControlN/(CaseN+ControlN)`, otherwise an existing `N`. `stats_EffectiveN` fills only rows that have none of those. `whichn: totalN` keeps an existing `N` and fills blanks from `stats_TotalN`. sBayesR and LDpred2 read that `N` column.

An LDpred2-auto chain is kept only when every stored point of its h² path and p path is finite, every effect and posterior inclusion probability is finite, h² > 0, and p is between 1e-4 and 0.5. One missing path point drops the chain. The effects written out are the mean of the remaining chains. If none remain, or the mean is not finite, the job stops and no posterior file is written.

If LDpred2 fails entirely, sBayesR and benchmark outputs are still produced.
`scores_ldpred2.gz` may be header-only and `augmented_ldpred2.gz` is simply not written
until a successful LDpred2 run populates `posteriors_mapped_ldpred2/`. The sBayesR
outputs (`augmented_sbayesr.gz`, `scores_sbayesr.gz`) are independent and unaffected.

## Output files (v2)

### Directory structure

```
<outdir>/sumstats/<sumstat_name>/
├── augmented_sbayesr.gz     # User output: sBayesR augmented sumstat (+ posterior_qc_pass when QC on)
├── augmented_ldpred2.gz     # User output: LDpred2 augmented sumstat (when run)
├── scores_sbayesr.gz        # User output: sBayesR PGS scores (full posteriors)
├── scores_sbayesr_qcd.gz    # User output: sBayesR PGS after posterior QC (when enabled)
├── scores_ldpred2.gz        # User output: LDpred2 PGS scores (when method run)
├── scores_ldpred2_qcd.gz    # User output: LDpred2 PGS after posterior QC (when enabled)
├── bench_score_sbayesr.gz   # User output: sBayesR benchmark PGS scores
├── bench_score_ldpred2.gz   # User output: LDpred2 benchmark PGS scores (when run)
├── variant_map.gz           # User output: variant map (RSID as col1; sBayesR map)
├── details/                 # Run metadata (steps.tsv, config copy, run summary)
│   └── ldpred2/             #   LDpred2 diagnostics (summary.tsv, chains.png; when run)
├── logs/                    # Pipeline and SLURM logs
└── work/                    # All intermediate/working files
    ├── formatted/           #   Per-chr formatted sumstat
    ├── filtered_sbayesr/    #   Per-chr filtered + matched (sBayesR)
    ├── filtered_ldpred2/    #   Per-chr filtered + matched (LDpred2)
    ├── posteriors/          #   Per-chr sBayesR posteriors
    ├── posteriors_ldpred2/  #   LDpred2 genome-wide .snpRes
    ├── posteriors_mapped/   #   sBayesR mapped posteriors (full)
    ├── posteriors_mapped_sbayesr_qcd/  # sBayesR mapped posteriors after QC (when enabled)
    ├── posteriors_qc_sbayesr/          # QC tables / summary (when enabled)
    ├── posteriors_mapped_ldpred2/
    ├── posteriors_mapped_ldpred2_qcd/  # LDpred2 mapped posteriors after QC (when enabled)
    ├── posteriors_qc_ldpred2/          # LDpred2 QC tables / summary (when enabled)
    ├── scores_ldpred2_qcd/  #   Per-chr LDpred2 QC'd score files
    ├── scores/              #   Per-chr sBayesR score files (full; legacy dir name)
    ├── scores_sbayesr_qcd/  #   Per-chr sBayesR QC'd score files
    ├── scores_ldpred2/      #   Per-chr LDpred2 score files
    ├── benchmark_sbayesr/   #   sBayesR benchmark work (per-chr pruning, scoring)
    ├── benchmark_ldpred2/   #   LDpred2 benchmark work
    ├── scores_combined_sbayesr/
    ├── scores_combined_sbayesr_qcd/
    └── scores_combined_ldpred2/
```

Only user-facing output files are at the sumstat root level. All intermediate and working data is under `work/`.
Legacy aliases `scores.gz` / `bench_score.gz` / `augmented_sumstat.gz` are **not** created.

### augmented_&lt;method&gt;.gz (per method)

Finalize writes **one self-contained augmented file per posterior method** —
`augmented_sbayesr.gz`, `augmented_ldpred2.gz` — rather than a single combined file with
`postEffect_<method>` columns.

Each file is **restricted to its own method's variant set** (the variants in that
method's LD reference that survived filtering/matching), keyed by `RSID` so users can
join on the variant map. The two methods' LD references contain largely different
variant sets, so the row counts differ — keeping them separate avoids one giant union
file padded with NAs for variants absent from a method's LD reference. CHR, POS, and
genoID are omitted because **RSID is the key** for lookups in `variant_map.gz`. The
method's benchmark effect is kept **inside** the same file (no separate augmented
benchmark file), so posterior vs. benchmark can be compared within the method's variant
set.

**Schema:**

```
# augmented_sbayesr.gz:
RSID  EffectAllele  OtherAllele  B  SE  Z  P  EAF  MAF  postEffect  benchEffect  [posterior_qc_pass]

# augmented_ldpred2.gz (adds the LDpred2 posterior inclusion probability):
RSID  EffectAllele  OtherAllele  B  SE  Z  P  EAF  MAF  postEffect  postp_ldpred2  benchEffect  [posterior_qc_pass]
```

- **From sumstat:** `RSID`, `EffectAllele`, `OtherAllele`, `B`, `SE`, `Z`, `P` — read from that method's per-chr matched files (`work/filtered_<method>/chr*_matched.tsv`).
- **EAF:** From the method's mapped posterior file (`Freq` when present). **SE** is derived in matched files via `add_beta_se` before saving.
- **Added:** `MAF` — genotype-based (`maf_computed.tsv`) with LD-ref EAF fallback.
- **Added:** `postEffect` — that method's posterior effect.
- **Added:** `postp_ldpred2` — LDpred2 posterior inclusion probability (LDpred2 file only).
- **Added:** `benchEffect` — that method's P+T benchmark weight (NA outside the pruned set).

Users who need chr/pos or genotype IDs join on `RSID` against the variant map.

**Memory use (finalize-output):** Each `augmented_<method>.gz` is built with a Unix
**sort + join** pipeline. B/SE/Z/P are extracted directly from that method's per-chr
matched files (already mapfile-restricted, ~1M rows), sorted by LDREF_SNPID, then joined
with the variant_map base table. The method's posteriors, benchmark effects, and MAF are
joined subsequently. No intermediate `sumstat_augmented.tsv.gz` is needed. Memory stays
low and independent of the original sumstat size.

### scores_sbayesr.gz / scores_sbayesr_qcd.gz / scores_ldpred2.gz

One gzipped score file per posterior method (v2.2). When that method's posterior QC is
enabled, `scores_sbayesr_qcd.gz` or `scores_ldpred2_qcd.gz` is also written (variants failing
`|Effect| > factor · |B|` excluded from scoring).

**Schema (each file):**
```
IID  SCORE_SUM  ALLELE_CT  N_VARIANTS
```

- `IID`: Sample identifier.
- `SCORE_SUM`: Sum of posterior-weighted allele scores across all chromosomes for that method.
- `ALLELE_CT`: Total allele count across chromosomes.
- `N_VARIANTS`: Number of variants used in scoring (may differ between methods).

### bench_score_&lt;method&gt;.gz (per method)

Benchmark PGS score output (observed GWAS effects, LD-pruned + MAF-filtered), produced
**per method** — `bench_score_sbayesr.gz`, `bench_score_ldpred2.gz` — because each
method's benchmark is restricted to that method's LD-reference variant set (so the
benchmark is a like-for-like P+T comparison within the same variant universe as the
Bayesian score it is judged against).
`bench_score_sbayesr.gz`.

**Schema (each file):**
```
IID  ALLELE_CT  SCORE1_SUM
```

- `IID`: Sample identifier.
- `ALLELE_CT`: Total allele count across chromosomes.
- `SCORE1_SUM`: Sum of benchmark scores across all chromosomes.

Only produced for methods whose benchmark step has been run (part of `--steps weights`).

### variant_map.gz

Sumstat-specific variant map for joining output files. **Column 1 is RSID** (from the liftover reference), so users can use it as a single key to map between augmented sumstat, score inputs, and any other outputs.

**Row set:** **All** variants in the LD reference that could be lifted over (full augmented LD ref). Variants not found in genotype have genotype columns set to `NA`; variants not matched when joining the sumstat have sumstat columns set to `NA`.

**Schema (RSID as col1, then canonical mapfile columns):**
```
rsid  chr  pos_b37  pos_b38  sumstat_snpid  sumstat_effectallele  sumstat_otherallele  geno_snpid  geno_a1  geno_a2  ldref_snpid  ldref_a1  ldref_a2  ldref_a2freq
```

- `rsid`: From liftover reference; **key for user-facing joins** between output files.
- Remaining columns: same as current v2 sumstat-specific variant map (chr, dual positions, per-source SNP IDs and alleles, LD ref EAF).

## Benchmark weights and scores (v2)

The benchmark provides a comparison PGS using **observed GWAS effects** (no Bayesian shrinkage) on a **pruned variant set**, following the same ideas as v1.

### Purpose
- Compare the main (sBayesR) score against a simple sum-of-effects score on LD-pruned variants.
- Use the same genotype data and the same filtered sumstat (effect estimates), but no posterior step.

### Benchmark weights
- **Source:** Filtered sumstat (same as posterior input): variant ID, allele, and effect (B or BETA).
- **Mapping:** Uses `GENO_ID` directly from the filtered file (resolved via chr:pos+alleles matching in the variant_map during filter-variants). No separate RSID-based mapping step.
- **No shrinkage:** Weights are the raw GWAS effects; no sBayesR posteriors.

### Benchmark score computation (v2)
1. **Input:** Filtered sumstat (per chromosome). Each row already has `GENO_ID` (genotype identifier, matched via chr:pos+alleles in the variant_map).
2. **Restrict to genotype-matched variants:** Only variants with a valid `GENO_ID` (not NA or ".") are scored.
3. **MAF filter:** Apply a MAF threshold (e.g. 0.05) so that very rare variants are excluded from the benchmark.
4. **LD pruning:** Run plink `--indep-pairwise` (e.g. 250 50 0.25) on the genotype-matched variant set to obtain a pruned list.
5. **Benchmark sumstat:** Build a 3-column file (genotype ID, allele, effect) for **pruned variants only**.
6. **Score:** Run plink `--score` with that file (no dosage denominator in v1-style; or cols=scoresums) to obtain per-sample benchmark scores.
7. **Combine:** Aggregate per-chromosome benchmark scores into a single benchmark score file (e.g. `benchmark.sscore` or combined table).

### Outputs
- **Benchmark weights:** Effectively the filtered sumstat restricted to pruned, genotype-matched variants, with genotype ID for scoring.
- **Benchmark scores:** Per-sample scores (e.g. `benchmark.sscore` or equivalent), comparable to the main score for correlation/QC.
- **Directory:** All benchmark work files live under `work/benchmark/` (alongside other intermediate step directories). The user-facing output is `bench_score.gz` at the sumstat root.

### Integration with augmented sumstat
- When the benchmark step has been run, **benchEffect** can be filled in the augmented sumstat (effect used in the benchmark score for that variant, or NA if not in the pruned set). This allows users to compare posterior vs benchmark effect per variant.

### Benchmark configuration
- **maf_threshold:** MAF filter for benchmark variant set (e.g. 0.05).
- **indep_pairwise:** LD pruning parameters for plink `--indep-pairwise` as `[window_kb, step, r2]` (e.g. 250, 50, 0.25). Configurable in `config.yaml` under `benchmark:`.

## Weights step (renamed from posteriors)

The step that produces scoring weights is named **weights** (not "posteriors") so that it covers both (1) **sBayesR posterior weights** and (2) **benchmark weights** (observed effects, LD-pruned). Both are run in the same phase and can be executed in parallel.

### Two array jobs, independent resource config
- **sBayesR weights array:** Runs `calc-posteriors` and `format-posteriors` per chromosome (posterior effects from sBayesR, mapped to genotype IDs). Resource configuration: **`slurm.weights_sbayesr`** (mem, cpus, time, max_parallel).
- **Benchmark weights array:** Runs `calc-benchmark` per chromosome (observed effects, MAF filter, LD pruning, benchmark score). Resource configuration: **`slurm.weights_benchmark`** (mem, cpus, time, max_parallel).

The driver submits **two separate SLURM array jobs** when `--steps weights` is requested, so sBayesR and benchmark can be tuned independently (e.g. more memory/cpus for sBayesR, lighter resources for benchmark). Both arrays run in the same step phase; the score step uses the sBayesR weights (posteriors_mapped); benchmark scores are written alongside.

### Step group and CLI
- **Step group:** `weights` (replaces `posteriors`). Running `--steps weights` runs: calc-posteriors, format-posteriors, calc-benchmark (all per-chromosome where applicable).
- **Concrete steps** remain: `calc-posteriors`, `format-posteriors`, `calc-benchmark` for direct invocation.

## Final output
Only at final output time, combine per-chromosome files into consolidated outputs
(`variant_map.gz`, augmented sumstat, main score file, etc.) for auditing and back-tracing.

## Separate finalize step (final output creation) — implemented

> **v2.2 note (per-method outputs):** the join recipe below was written for the original
> single-method, single-`augmented_sumstat.gz` design. In v2.2 the **same** sort+join
> pipeline is run **once per posterior method**, each time restricted to that method's
> variant set and its own matched files / mapped posteriors / benchmark, emitting
> `augmented_<method>.gz` (sBayesR: 11 cols; LDpred2: +`postp_ldpred2`). `augmented_sumstat.gz`
> / `bench_score.gz` are legacy names only (not created). See the
> **augmented_&lt;method&gt;.gz (per method)** subsection under "Output files (v2)" above for
> the authoritative current schema. Where this section says `work/benchmark/` or
> `posteriors_mapped/`, read the per-method equivalents (`work/benchmark_<method>/`,
> `posteriors_mapped[_ldpred2]/`).

**Problem:** Today `score` includes calc-score (array) plus combine-scores and finalize-output run **in the driver process** after the score array. Finalize-output is memory-heavy (large awk over variant_map + full augmented sumstat); with a small driver (e.g. 5g) it can OOM on large sumstats.

**Idea:** Introduce a dedicated **finalize** step group so final output creation is a separate phase and can be given its own resources (including higher memory when submitted as a SLURM job).

### 1. Step group and order

- **score** = `calc-score` only (per-chromosome scoring; array when using --sbatch).
- **finalize** = `combine-scores` + `finalize-output` (single, non-array: merge chr scores, then build all final deliverables).
- **STEP_GROUP_ORDER:** `prep` → `sumstat` → `weights` → `score` → **`finalize`**.

So:

- `--steps score` runs only the calc-score step (and, in current implementation, nothing merges scores yet; see below).
- `--steps score,finalize` (or `--steps sumstat,weights,score,finalize`) runs calc-score then combine-scores then finalize-output.
- `--all` would run prep, sumstat, weights, score, **finalize**.

Concrete steps inside **finalize**:

- **combine-scores:** Merge per-chr score files into `scores_<method>.gz`, and into `scores_<method>_qcd.gz` when posterior QC is on.
- **finalize-output:** Create `bench_score_<method>.gz` and `augmented_<method>.gz` (reads per-chr posteriors and matched files directly), `variant_map.gz`, copy config, run summary, stepwise details.

#### Joins in the finalize step

All joins in finalize are done so that **no large dataset is fully loaded into memory**; large inputs are either streamed or joined via Unix `sort` + `join`.

| Sub-step | Inputs | Join strategy | Memory |
|----------|--------|----------------|--------|
| **combine-scores** | Per-chr `chr*.sscore` | No join; concatenate/aggregate score files. | One stream at a time. |
| **augmented_sumstat.gz** | variant_map, per-chr matched files, per-chr `chr*.snpRes` (posteriors), maf_computed.tsv (or ldref_eaf), benchmark score_input | **Sort + Unix join:** (1) Extract variant_map base, sort. (2) Extract B,SE,Z,P from matched files, sort. (3) Join vm+matched. (4) Concatenate per-chr posteriors, extract RSID+Freq+Effect, sort; join adds EAF+postEffect. (5) Join+benchmark (handle empty). (6) Join+MAF. Emit 11-column schema. | Sort+join of ~1M rows; no large file in memory. |
| **variant_map.gz** | variant_map.tsv (from prep or sumstat) | No join; reorder columns so RSID (ldref_snpid) is col1, then gzip. | One line at a time. |

`augmented_sumstat.gz` reads B/SE/Z/P directly from the per-chr matched files (already mapfile-restricted during filter-variants, ~1M rows), and EAF/postEffect directly from the per-chr posterior files (`posteriors_mapped/chr*.snpRes`). These are joined with the variant_map, benchmark effects, and MAF (from `maf_computed.tsv`, falling back to `ldref_eaf.tsv`). No intermediate `posteriors_combined.tsv` or `sumstat_augmented.tsv.gz` is generated.

#### Plan: All joins via Unix join

**Goal:** Every join in finalize uses Unix `sort` + `join` only; no in-memory hash lookups for join keys. Memory stays flat regardless of file size.

**Conventions:** Tab-separated. **All sort and join in finalize must use `LC_ALL=C`** for locale-independent, byte-order-consistent ordering and matching (same as prep): run `LC_ALL=C sort ...` and `LC_ALL=C join ...` for every sort and join. Example: `LC_ALL=C sort -t $'\\t' -k<keycol>,<keycol>`; `LC_ALL=C join -t $'\\t' ...`. Strip headers before sort/join; prepend header to final output. One temp dir for intermediates.

**1. augmented_sumstat.gz** — Four joins on ldref_snpid. (a) variant_map base (ldref_snpid, geno_snpid, EA, OA) sorted. Per-chr matched files: extract LDREF_SNPID, B, SE, Z, P (SE is derived before saving matched files); sorted. `join -a 1` on ldref_snpid. (b) Per-chr posteriors (`posteriors_mapped/chr*.snpRes`): concatenate (skip headers), extract RSID(=ID), Freq, Effect; sort by RSID; `join -a 1` adds EAF and postEffect. No intermediate `posteriors_combined.tsv` file is created. (c) benchmark scores: extract per-variant benchmark effect from `work/benchmark/work_chr*/score_input.tsv`; map GENO_ID to LDREF_SNPID via variant_map (excluding `.` geno IDs); `join -a 1` adds benchEffect (NA when bench_sorted is empty). (d) MAF from `maf_computed.tsv` (genotype-based, computed in prep) or `ldref_eaf.tsv` (LD ref fallback); `join -a 1` adds MAF. Emit RSID, EA, OA, B, SE, Z, P, EAF, MAF, postEffect, benchEffect (11 columns); gzip. **Key design rule: `augmented_sumstat.gz` row set = variant_map; B/SE/Z/P come from matched files (with derived SE); posteriors are read directly from per-chr work files.**

**2. variant_map.gz** — No join; reorder cols so RSID is col 1, gzip.

**Efficiency:** (1) Sort each input file once; reuse the same sorted file if it is joined multiple times (e.g. posteriors sorted by RSID). (2) When writing join output, put the *next* join key in column 1 so the next step is a single `LC_ALL=C sort -k1,1` with no column reordering. (3) Use one temp dir for all intermediates; delete at end of finalize-output. (4) For per-chr matched file inputs, use a single streaming awk to extract columns; avoid reading full files into memory. (5) combine-scores stays concatenate-only (no join). (6) Use `join -a 1 -e NA` where the driver row set must be preserved (e.g. variant_map as driver in augmented_sumstat.gz). **(7) `augmented_sumstat.gz` reads B/SE/Z/P directly from per-chr matched files — no intermediate `sumstat_augmented.tsv.gz` is generated. The matched files are already mapfile-restricted (~1M rows), so sorting is fast.** **(8) Filter-variants saves `filtered/chr*_matched.tsv` (post-SE-derivation, pre-QC matched sumstat with LDREF_SNPID + GENO_ID, "0" column stripped) alongside the filtered outputs. This small I/O cost during filter-variants eliminates the most expensive finalize operation.** **(9) MAF is derived from `maf_computed.tsv` (genotype-based allele frequency, computed once during `--steps prep` via plink2 `--freq`), with `ldref_eaf.tsv` as fallback. The prep step always runs `compute_maf_from_genotypes()` to ensure genotype MAF is available for both the augmented sumstat and the benchmark step.**

### 2. SLURM behaviour (--sbatch)

- **Driver** runs: format-sumstat → sumstat array → weights_sbayesr array → weights_benchmark array → score array. It does **not** run combine-scores or finalize-output in-process.
- After the **score array** completes, the driver **submits one SLURM job** for the **finalize** step (single job, no array), with its own resources, e.g.:
  - **slurm.finalize:** `{ mem: 16g, cpus: 1, time: 1:00:00 }` (configurable; higher mem for large sumstats).
- The driver **waits** for this finalize job to complete (same pattern as for arrays), then exits. Optionally it could run cleanup if `--cleanup` is set.

So:

- Driver stays small and only orchestrates; it never runs the heavy finalize-output.
- Final output creation always runs in a dedicated job with `slurm.finalize`, avoiding driver OOM.

### 3. Config

```yaml
slurm:
  # ... existing keys ...
  score:    { mem: 10g, cpus: 4, time: '01:00:00', max_parallel: 22 }
  finalize: { mem: 16g, cpus: 1, time: '1:00:00' }   # single job, no array
```

### 4. CLI (implemented: explicit finalize)

- **Default for per-sumstat pipeline:** Users today run `--steps sumstat,weights,score`. With the new split, to get the same end-to-end result they would run `--steps sumstat,weights,score,finalize` (or we keep “score” in the CLI to mean “score + finalize” for backward compatibility and only split internally for SLURM; see below).
- **Option A (explicit finalize):** Require `finalize` in `--steps` when final outputs are desired. Docs and examples use `sumstat,weights,score,finalize`.
- **Option B (score implies finalize):** When user requests `--steps score`, the pipeline runs both the score group (calc-score) and the finalize group (combine-scores, finalize-output). For **--sbatch** only, we still submit finalize as a **separate job** with slurm.finalize, so the driver never runs finalize in-process. So CLI stays “score” but SLURM gains a dedicated finalize job.

Recommendation: **Option B** — keep `--steps score` meaning “score + finalize” for CLI/docs; implement the split only in the SLURM path (submit finalize as a separate job with slurm.finalize after the score array). That way we fix the OOM and resource story without changing user-facing step names.

### 5. Summary

| Aspect | Current | Proposed |
|--------|--------|----------|
| score group | calc-score, combine-scores, finalize-output | calc-score only (finalize = separate group) |
| finalize group | (none) | combine-scores, finalize-output |
| --sbatch after score array | Driver runs combine-scores + finalize-output (can OOM) | Driver submits one **finalize job** (slurm.finalize); driver waits. |
| Config | slurm.score only | slurm.score + **slurm.finalize** (e.g. mem: 16g) |

**Status:** Finalize step group, slurm.finalize, and driver finalize job are implemented. CLI uses explicit `finalize` in `--steps`.

### What needs to be done (finalize and outputs)

1. **Plan: All joins via Unix join** — **Implemented.** Every join in finalize uses `LC_ALL=C sort` + `LC_ALL=C join` only; no in-memory hash lookups for join keys.
   - **augmented_sumstat.gz:** Four Unix joins with LC_ALL=C (variant_map + matched files + per-chr posteriors [EAF+postEffect] + benchmark effects + MAF); one awk emits final 11 columns. No intermediate files (posteriors_combined, sumstat_augmented) needed.

2. **benchEffect in augmented_sumstat.gz** — **Implemented.** When the benchmark step has been run, benchEffect is filled from the per-chromosome benchmark score input files (GENO_ID mapped to LDREF_SNPID via variant_map, excluding `.` geno IDs to prevent join explosion). NA for variants not in the pruned set. Empty benchmark data (no `score_input.tsv`) falls back to all-NA benchEffect.

3. **Benchmark uses GENO_ID directly** — **Implemented.** `calc-benchmark` extracts `GENO_ID`, `EffectAllele`, `B` directly from the filtered file using header-based column lookup. The filtered file's `GENO_ID` is resolved via chr:pos+alleles in the variant_map during filter-variants. No separate RSID-based mapping step.

4. **EAF column in augmented_sumstat.gz** — **Implemented.** The EAF (effect allele frequency) used by SBayesR for the posterior calculation is included from the posteriors file `FREQ` column.

5. **No posteriors_combined file** — **Implemented.** Per-chr posterior files (`posteriors_mapped/chr*.snpRes`) are read directly during the augmented_sumstat join. No intermediate `posteriors_combined.tsv` is created; the per-chr work files serve as the source of truth.

6. **Output file naming** — **Implemented.** Per method: `scores_<method>.gz`, `scores_<method>_qcd.gz` when posterior QC is on, `bench_score_<method>.gz`, `augmented_<method>.gz`, and `variant_map.gz`. The old names `scores.gz`, `augmented_sumstat.gz`, and `bench_score.gz` are not written.

7. **Clean output directory** — **Implemented.** Only those user-facing files sit at the sumstat root, plus `details/`. Intermediate files are under `work/`, including `work/benchmark_sbayesr/` and `work/benchmark_ldpred2/`.

## SLURM submission system (`--sbatch`)

### Overview
The `--sbatch` flag provides integrated SLURM job submission. It handles two distinct
workflows: **prep jobs** and **per-sumstat driver jobs**.

### Submission modes

1. **Prep job** (`--sbatch --steps prep`):
   - Submits a lightweight **driver job** for prep.
   - The driver runs `prep-ldref` (including liftover augmentation if not cached),
     then `prep-genotypes`, then submits a **prep array** (one task per chromosome)
     for `prep-inclusion-list`.
   - After the array completes, the driver combines per-chromosome maps and
     creates the final inclusion list.
   - Resources configured via `slurm.prep: { mem, cpus, time, max_parallel }`.
   - Logs written to `<outdir>/prep/logs/slurm/`.

2. **Per-sumstat driver job** (`--sbatch --steps sumstat,weights,score -i <sumstat>`):
   - Submits a lightweight **driver job** that orchestrates the full per-sumstat workflow.
   - The driver job runs `sumstat` directly (not chromosome-parallel).
   - For `weights`, the driver submits **two** SLURM array jobs (sBayesR weights and benchmark weights),
     each independently configurable. For `score`, it submits one array. The driver waits for each array
     to complete before proceeding.
   - Resources for the driver configured via `slurm.driver: { mem, cpus, time }`.
   - Logs written to `<outdir>/sumstats/<sumstat_name>/logs/slurm/`.

### Driver job architecture

```
User submission                     SLURM cluster
     │
     ▼
./pgscalculator.sh --sbatch --steps sumstat,weights,score -i sumstat_814
     │
     └──► Driver job (pgs_sumstat_814_driver) ──────────────────────────────────►
              │
              ├── [1] Runs format-sumstat directly (chr split only, no liftover needed)
              │
              ├── [2] Submits sumstat array (1-22%max_parallel)
              │       └── Per-chr: mapfile join, EAF fill, filter, reduce
              │       └── Waits for all tasks to complete
              │
              ├── [3] Submits weights_sbayesr array (1-22%max_parallel)
              │       └── Per-chr: calc-posteriors, format-posteriors
              │       └── Waits for all tasks to complete
              │
              ├── [4] Submits weights_benchmark array (1-22%max_parallel)
              │       └── Per-chr: calc-benchmark
              │       └── Waits for all tasks to complete
              │
              ├── [5] Submits score array (1-N%max_parallel)
              │       └── Waits for all tasks to complete
              │
              └── [6] Runs combine-scores, finalize-output directly
```

### Array job details
- **One task per chromosome**: Each array task runs a single chromosome.
- **max_parallel**: Configurable via `slurm.<step>.max_parallel` (default: 22).
  Set to 1 to serialize chromosome processing.
- **Job array syntax**: Uses SLURM `--array=1-N%max_parallel`.
- **Chromosome file**: The driver writes a temporary `<job_name>.chromosomes.txt` file
  and each task reads its chromosome from line `$SLURM_ARRAY_TASK_ID`.
- **Score step special handling**: The array runs only `calc-score`; the driver runs
  `combine-scores` and `finalize-output` after the array completes.

### Config structure

```yaml
slurm:
  account: ibp_pipeline_pgscalculator
  partition: normal

  # Lightweight driver job (submits arrays for sumstat/weights/score)
  driver: { mem: 1g, cpus: 1, time: '02:00:00' }

  # Prep driver + array (sumstat-agnostic)
  prep: { mem: 2g, cpus: 1, time: '02:00:00', max_parallel: 22 }

  # Sumstat array (one task per chromosome, after format-sumstat splits)
  sumstat: { mem: 1g, cpus: 1, time: '00:30:00', max_parallel: 22 }

  # Weights: two array jobs, independently configurable
  weights_sbayesr:  { mem: 20g, cpus: 6, time: '01:00:00', max_parallel: 22 }
  weights_benchmark: { mem: 2g, cpus: 2, time: '00:30:00', max_parallel: 22 }

  # Score array (one task per chromosome with mapped posteriors)
  score: { mem: 10g, cpus: 4, time: '01:00:00', max_parallel: 22 }

# Benchmark calculation (MAF and LD pruning)
benchmark:
  maf_threshold: 0.05
  indep_pairwise: [250, 50, 0.25]   # window_kb, step, r2 for plink --indep-pairwise
```

### Log locations
- **Prep logs**: `<outdir>/prep/logs/slurm/pgs_prep_<jobid>.out`
- **Driver logs**: `<outdir>/sumstats/<name>/logs/slurm/pgs_<name>_driver_<jobid>.out`
- **Array logs**: `<outdir>/sumstats/<name>/logs/slurm/pgs_<name>_<step>_<arrayid>_<taskid>.out`

### Constraints
- **Prep must run alone**: `--sbatch --steps prep` cannot be combined with other steps.
- **Sumstat requires -i**: Per-sumstat steps require `-i <sumstat_dir>`.
- **No interactive arrays**: SLURM arrays are submitted and the driver waits for
  completion using `squeue` polling.

### Failure handling (chromosome-level)

The system uses a **continue-on-failure** strategy: individual chromosome failures
do not abort the entire run. Instead, placeholder files are written and downstream
steps can proceed (producing partial results).

#### Current behavior by failure scenario

| Scenario | Driver behavior | Step behavior | Final output |
|----------|-----------------|---------------|--------------|
| **One chromosome fails** | Logs warning, continues | Writes placeholder `.snpRes` (header-only) + `FAILED` marker | Partial score (missing that chr) |
| **Several chromosomes fail** | Logs warning per failure, continues | Placeholders for each failed chr | Partial score (missing failed chrs) |
| **All chromosomes fail** | Logs warning, continues to next step | All placeholders | Empty `scores.gz` (header-only) |

#### Placeholder mechanism

When a chromosome fails at any step, the step writes:
1. **Placeholder output file**: Header-only file (e.g., `chr5.snpRes` with just the column headers).
2. **FAILED marker**: File indicating failure reason (e.g., `work_chr5/FAILED` containing `sbayesr_failed`).

This allows downstream steps to:
- Detect the failure (by checking for `FAILED` markers or header-only files).
- Skip processing for that chromosome without crashing.
- Produce partial results from successful chromosomes.

#### Failure markers by step

| Step | Placeholder file | Failure marker |
|------|------------------|----------------|
| filter-variants | `filtered/chr<N>_filtered.tsv` | `filtered/FAILED_chr<N>` |
| calc-posteriors | `posteriors/chr<N>.snpRes` | `posteriors/work_chr<N>/FAILED` |
| format-posteriors | `posteriors_mapped/chr<N>.snpRes` | `posteriors_mapped/FAILED_chr<N>` |
| calc-score | `scores/chr<N>.sscore` | `scores/FAILED_chr<N>` |
| combine-scores | (no placeholder; writes header-only `scores.gz` if all empty) | — |

#### Driver-level monitoring

The driver job:
1. **Submits array** and polls `squeue` until all tasks finish.
2. **Counts failures**: Uses `sacct` to detect FAILED/TIMEOUT/OOM tasks.
3. **Logs warning**: `"Warning: SLURM array job X for step 'weights_sbayesr' (or 'weights_benchmark') had failed/unknown task(s)."`.
4. **Continues**: Does not abort; downstream arrays are submitted.
5. **Sanity-checks outputs**: After each array, verifies expected files exist; logs warning if missing.

#### Failure reasons tracked in FAILED markers

- `filtered_sumstat_missing`: No filtered sumstat input for this chromosome.
- `format_for_sbayesr_failed`: Could not generate sbayesR input file.
- `ma_missing`: sbayesR input file was not created.
- `ldref_missing`: LD reference files not found for chromosome.
- `sbayesr_failed`: gctb/sbayesR exited non-zero.
- `sbayesr_no_output`: gctb ran but produced no `.snpRes` output.
- `posteriors_missing`: Posteriors file missing for format-posteriors step.
- `mapped_posteriors_missing`: Mapped posteriors missing for score step.

#### Implications

- **Partial results are valid**: A run with 20/22 successful chromosomes produces a
  usable (if incomplete) PGS score.
- **All-fail produces empty output**: If every chromosome fails, `scores.gz` contains
  only headers; downstream analysis should detect this.
- **Logs are essential**: Check `FAILED` markers and SLURM logs to diagnose failures.
- **No automatic retry**: Failed chromosomes are not retried; manual re-run is required.

### Intended workflow

```bash
# Step 1: Prep (shared across all sumstats)
./pgscalculator.sh --config config.yaml --steps prep --sbatch

# Step 2: Per-sumstat (can submit many in parallel; each gets its own driver job)
./pgscalculator.sh --config config.yaml --steps sumstat,weights,score,finalize -i /path/to/sumstat_814 --sbatch
./pgscalculator.sh --config config.yaml --steps sumstat,weights,score,finalize -i /path/to/sumstat_815 --sbatch
# ... etc
```

---

## Criteria checklist
- Mapfile uses a single `chr` with **dual position columns** (`pos_b37`, `pos_b38`) for build support.
- Mapfile contains all three source SNP IDs and their allele columns.
- Prep step is sumstat-agnostic; the prep mapfile contains all LD ref liftover variants (genotype columns NA where no match). Training is the sumstat ∩ that method's LD reference ∩ the genotype panel.
- Prep step supports **GRCh38 genotypes** via pre-augmented LD reference (liftover done once in `prep-ldref`).
- Matching is always by **chr:pos + alleles** (using appropriate position column based on genotype build).
- SNP inclusion lists are always derived from the mapfile (prep or sumstat mapfile).
- Sumstat step attaches `sumstat_*` via `chr/pos_b38 + alleles` (native GRCh38 coordinates).
- Sumstat `EAF` is filled only from LD reference EAF (`ldref_a2freq`) when missing;
  `EAF_1KG` is not used.
- Prep MAF is plink2 `--freq`, or `min(af, 1-af)` from `genotype_variants`. `filter-variants` does not apply a user MAF or INFO file. Inclusion lists are optional `qc`, `gt`, `ss`, and `ld`; a missing file is skipped.
- Conversions to/from LD reference and genotype IDs only use the mapfile.
- Final output includes the full mapfile (`variant_map.gz`) with both position columns.
- Output files (v2.2): one `augmented_<method>.gz` **per posterior method** (restricted to that method's trained variant set), each with RSID + sumstat effect columns + EAF + MAF + postEffect (+ `postp_ldpred2` for LDpred2) + benchEffect (+ `posterior_qc_pass` when that method's QC tables exist). `scores_sbayesr.gz` / `scores_ldpred2.gz`, and `scores_<method>_qcd.gz` when posterior QC is on; `bench_score_<method>.gz`; `variant_map.gz` has RSID (liftover-derived) as col1. The prep map still lists LD-reference rows whose genotype columns are NA; those rows are not trained. No back-compat `scores.gz` / `augmented_sumstat.gz` aliases.
- Scoring uses posteriors file only (no separate inclusion list for scoring).
- Benchmark: LD pruning + MAF filter + plink --score with observed effects; benchmark weights/scores as in v1-style.
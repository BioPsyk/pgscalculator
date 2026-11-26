# SBayesRC experiment (`adding-sbayesrc`)

Record of the v1 Nextflow branch `adding-sbayesrc`, kept so the work can be
recovered without the branch. Written 2026-11-26. The branch was not merged.
pgscalculator v2 does not implement SBayesRC, and the current plan is not to
add it. The reference files downloaded for the experiment are still on disk
(see below). They are gitignored.

## Where the branch was

| | |
|---|---|
| Local tip | `61b6775` (2025-11-27), 8 commits ahead of origin |
| Origin tip | `01ad64d` (2025-08-23) |
| Merge base with `main` | `bf33aa6` |
| Stack | v1 Nextflow (`main.nf`, `modules/`, `conf/sbayesrc.config`) |

Twelve commits, oldest first:

| Commit | Date | What it did |
|---|---|---|
| `fcbf85c` | 2025-08-22 | Nextflow skeleton: `conf/sbayesrc.config`, `wf_sbayesrc.nf`, posterior and score processes. Annotation path was a placeholder. |
| `1eb1e9a` | 2025-08-23 | Performance notes and a v1 README example. |
| `5813c30` | 2025-08-23 | Reference paths and download URLs. |
| `01ad64d` | 2025-08-23 | Annotation inventory: 8,140,663 SNPs, 97 annotations. This was `origin/adding-sbayesrc`. |
| `d314726` | 2025-09-02 | Point the config at the real annotation file. HapMap3 and imputed LD had been downloaded. |
| `84369fe` | 2025-09-02 | Call GCTB with `--ldm-eigen` on the LD directory, not `--ldm` on one block file. |
| `e1949ff` | 2025-09-02 | Map variants from `snp.info`, not `ldm.info`. `ldm.info` is block-level and produced empty posterior files. |
| `37fea3b` | 2025-09-04 | Column map for the SBayesRC `snp.info` header. |
| `eb4536d` | 2025-09-04 | Pass `params.lddir` straight through. `ldbin.getParent()` became `null/ldm.info` and GCTB failed. |
| `0d18c1d` | 2025-09-04 | `bin/validate_sbayesrc_variant_mapping.sh`. |
| `b730ffc` | 2025-09-04 | Validation warns and continues instead of `exit 1`, so the log shows the real mapping failure. |
| `61b6775` | 2025-11-27 | Mapping scripts, including debug copies. Resource notes. The wired Nextflow process calls the debug script. |

## What SBayesRC needs that sBayesR does not

SBayesRC (Zheng et al., Nature Genetics 2024, doi:10.1038/s41588-024-01704-y)
is GCTB `--sbayes RC` plus a genome-wide functional annotation file and an
eigenvalue LD reference. sBayesR is `--sbayes R` on the per-chromosome UKB
sparse LD (`--ldm`). The two LD layouts are not interchangeable.

GCTB invocation the branch settled on, one job per chromosome, but the LD
prefix is the whole directory:

```bash
gctb --sbayes RC \
  --gwas-summary chrN.ma \
  --ldm-eigen ${lddir} \
  --annot references/sbayesrc/annotations/annot_baseline2.2.txt \
  --gamma 0.0,0.01,0.1,1 \
  --pi 0.95,0.02,0.02,0.01 \
  --burn-in 2000 --chain-length 10000 --out-freq 10 \
  --p-value 0.99 --rsq 0.95 --thread 6 --seed 80851 --thin 10 \
  --unscale-genotype --exclude-mhc --impute-n \
  --out chrN
```

`chrN.snpRes` was renamed to `chrN.posteriors`. A chromosome whose summary
file had only a header produced an empty posterior file instead of calling
GCTB. Score columns in the v1 config were `2 5 8`. `whichN` in that config
was `totalN`.

## Reference data still on disk

Gitignored, under the repo:

`pgscalculator/references/sbayesrc/`

| Path | On disk (2026-11-26) | Role |
|---|---|---|
| `annotations/annot_baseline2.2.txt` | 1.9 GB (zip 294 MB also kept) | BaselineLD 2.2 annotations. Márquez-Luna 2021, doi:10.1038/s41467-021-25171-9. 8,140,663 SNPs, 97 annotations each. |
| `ld-hapmap3/ukbEUR_HM3/` | 3.1 GB with the zip | ~1M HapMap3 SNPs. The test LD. |
| `ld-imputed/ukbEUR_Imputed/` | 64 GB with the zip (zip alone 54 GB) | ~7M imputed SNPs. The production LD. |
| `download_sbayesrc_data.sh` | | wget + unzip for the two LD zips. Does not download the annotation zip. |

Both LD directories contain `snp.info` and `block*.eigen.bin` (593 files
each). `snp.info` header, confirmed on both sets:

```text
Chrom  ID  Index  GenPos  PhysPos  A1  A2  A1Freq  N  Block
```

Example HapMap3 row: `1  rs4970383  0  0  838555  A  C  0.247625  20000  1`.

Download URLs used (SBayesRC resources v2.0):

- https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/Annotation/annot_baseline2.2.zip
- https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/LD/HapMap3/ukbEUR_HM3.zip
- https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/LD/Imputed/ukbEUR_Imputed.zip

Method and code: https://github.com/zhilizheng/SBayesRC

The 97 annotations group into coding and regulatory elements (UCSC coding,
enhancers, promoters, CTCF, DHS, TFBS), histone marks (H3K27ac, H3K4me1,
H3K4me3, H3K9ac), conservation (GERP, PhastCons), population-genetic bins
(MAF bins, recombination, nucleotide diversity, background selection), and
QTLs (GTEx eQTL, BLUEPRINT H3K27ac / H3K4me1 / methylation). Both LD sets
are subsets of the 8.14M annotated SNPs, so one annotation file covers both.

## `snp.info` is not the sBayesR `ldm.info`

sBayesR sparse LD metadata is one row per SNP with a different column order
(`Chrom ID GenPos PhysPos A1 A2 ...`). Feeding that layout, or the SBayesRC
block file `ldm.info`, into the sBayesR mapper matched nothing and the
posterior files came out empty.

The mapper has to read `snp.info` and emit `Chrom:PhysPos`, A1, A2, ID:

```bash
awk 'NR>1 {print $1":"$5, $6, $7, $2}' snp.info
```

That is columns 1 and 5, then 6, 7, and 2. The sBayesR mapper uses
`$1":"$4, $5, $6, $2` because physical position sits in column 4 there.

The rest of the allele join was copied from `variant_map_for_sbayesr.sh`:
sort, join sumstat to genotypes to this LD table, keep rows whose alleles
match directly or as a strand flip, and keep rows whose LD alleles are
`NA`. Output header:

```text
b37  b38  ss_SNP  ss_A1  ss_A2  pvar_SNP  pvar_A1  pvar_A2  ld_SNP  ld_A1  ld_A2
```

Those `join -o` calls on the branch are the unquoted multi-token form
(`-o 1.1 1.2 1.3`). uutils `join` 0.8 rejects that. See
`docs/uutils-join-field-spec.md` before reusing the scripts.

## Failures that were actually chased

1. **Empty posteriors.** Cause: variant map built from `ldm.info` (block
   records) instead of `snp.info`. Fixed in the branch by the column map
   above.
2. **`null/ldm.info`.** Nextflow took the parent of a dummy block path and
   got null. Fixed by passing `params.lddir` as `--ldm-eigen`.
3. **SIGPIPE, exit 141, on large maps.** Seen when the map step sorted and
   joined a 430k-variant sumstat against a SNP list of tens of millions of
   lines, with about 1 CPU and 2 GB. The branch raised the Nextflow process
   to 6 CPUs and 20 GB for the map (1 h) and 6 CPUs and 12 GB for GCTB
   (2 h). The SNP list is symlinked into the work directory (`ln -s`), not
   copied. An earlier note suggested 4 CPU / 8 GB for the map; the tip of
   the branch is the 6 CPU / 20 GB setting.
4. **Validation hid the real error.** `validate_sbayesrc_variant_mapping.sh`
   checks that the files exist, that `snp.info` has `Chrom`, `ID`,
   `PhysPos`, `A1`, `A2`, and that the chromosome has rows in the sumstat,
   the pvar, and `snp.info`. It prints three parsed `Chrom:PhysPos A1 A2 ID`
   lines and a rough overlap ceiling (the smallest of those three counts).
   After `b730ffc` a missing file or an empty chromosome is a warning, not
   a failed process.

Standalone checks recorded on the branch: 3, 1,000, and 10,000 variants
mapped. That does not say a full 22-chromosome posterior run finished. The
process that Nextflow actually calls is `variant_map_for_sbayesrc_debug_v2.sh`,
not `bin/variant_map_for_sbayesrc.sh`. The debug, `debug_v2`, and `nocp`
copies differ by logging and by whether the SNP list is copied or linked.

## Resources the branch quoted

From the SBayesRC docs and from the v1 README example, not from a finished
pgscalculator production run:

| LD | SNPs | Runtime they quoted | Memory they quoted |
|---|---|---|---|
| HapMap3 | ~1M | 30 min–2 h | 10–20 GB, 6 cores minimum |
| Imputed | ~7M | 2–8 h | 20–40 GB; 22 cores and 40 GB called the production setting |

Storage they planned for: 50 GB minimum, 100 GB when the imputed LD is in
use. The imputed tree on disk is about 64 GB including the zip.

Known upstream issues they copied down: Ubuntu 22.04 openBLAS 0.3.20 breaks
the matrix code; CentOS 7's default R is too old for RcppEigen. Their
suggested workaround was R from Anaconda. Tested OS list they recorded:
CentOS > 7, Debian > 9, Ubuntu > 20.04, macOS > 11.

## Why this stayed off `main`

The implementation is the retired Nextflow pipeline (`main.nf` and
`modules/`), which v2 removed. v2 trains sBayesR and LDpred2 only. Reviving
SBayesRC means a new v2 step, not a merge of this branch: `--sbayes RC`,
`--ldm-eigen` on one of the two directories above, `--annot` on
`annot_baseline2.2.txt`, and a variant map that reads `snp.info` with the
column order in this note.

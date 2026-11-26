# uutils `join -o` and `fix-uutils-join-tests`

Record of branch `fix-uutils-join-tests`, kept so the change can be recovered
without merging it. Written 2026-11-26. The branch was not merged: the
portability fix that `main` uses landed earlier the same day as commit
`6898563` ("Phase 0: uutils-compatible join + test hygiene").

## Where the branch was

| | |
|---|---|
| Branch | `fix-uutils-join-tests` and `origin/fix-uutils-join-tests`, deleted 2026-11-26 after this note |
| Commit | `339558d3ad73dfc766d0a275d7677978f21c64e3` (2026-05-26) |
| Parent | `0c19d28` ("Phase 1: prep-inclusion-list-ldpred2 step + sBayesR rename"), which is an ancestor of `main` |

`git cherry` marked `339558d` as not applied on `main`. The three-file diff
below is the whole branch. The branch refs are gone; this note is the record.

## The failure

uutils coreutils `join` 0.8 (the Rust implementation, clap-parsed; present in
the Ubuntu 25.10 / 26.04 images, including
`sif/ibp-pgscalculator-base_version-0.6.0.new.sif`) takes exactly one `FORMAT`
argument for `-o`.

GNU `join` historically accepted several field tokens after `-o`:

```bash
join -o 1.1 1.2 1.3 file1 file2
```

uutils rejects the extra tokens (`unexpected argument '1.2' found`).

Two spellings work on both GNU coreutils `join` (comma form since 8.0) and
uutils 0.8:

```bash
join -o "1.1 1.2 1.3" file1 file2   # one quoted argument, spaces
join -o '1.1,1.2,1.3' file1 file2   # one argument, commas
```

## What `main` already does

`6898563` (2026-05-26, on `main` and `origin/main`) changed
`bin/variant_map_for_sbayesr.sh` to the quoted space-separated form. That
commit's message says the full `tests/unit/` suite passed in both the Ubuntu
26.04 image (uutils 0.8) and the Ubuntu 24.04 image (GNU coreutils 9.4).

The calls on `main` are still:

```bash
LC_ALL=C join -1 1 -2 4 -o "2.1 2.2 2.3 2.4" \
  "snp2_sorted_fixed.tmp" bim2_sorted_1.tmp > join0.tmp

LC_ALL=C join -1 1 -2 1 -o "1.1 1.2 1.5 1.3 1.4 2.4 2.2 2.3" \
  ss2_sorted.tmp bim2_sorted_2.tmp > join1.tmp

# same build:
LC_ALL=C join -1 1 -2 1 -a 1 -e 'NA' \
  -o "1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8 2.4 2.2 2.3" \
  join1.tmp ld2_sorted.tmp > join2.tmp

# different build (after sort -k2,2):
LC_ALL=C join -1 2 -2 1 -a 1 -e 'NA' \
  -o "1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8 2.4 2.2 2.3" \
  join1.resorted.tmp ld2_sorted.tmp > join2.tmp
```

This is the adopted fix. A dropped quote turns it back into the multi-token
form that uutils rejects.

## What the branch would have added

`339558d` starts from the quoted form and does two things `main` does not have.

### 1. Comma-separated `-o`

Same four calls, with the field list as one comma-separated argument:

```bash
-o '2.1,2.2,2.3,2.4'
-o '1.1,1.2,1.5,1.3,1.4,2.4,2.2,2.3'
-o '1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,2.4,2.2,2.3'   # both build branches
```

The commit treats this as harder to regress: losing the quotes still leaves a
single `FORMAT` argument. Output columns are unchanged.

### 2. Test `PATH` so the repo script wins over the image

`docker/Dockerfile` copies `bin/` to `/pgscalculator/bin/` and sets

```dockerfile
ENV PATH="/pgscalculator/bin:${PATH}"
```

`tests/run-unit-tests.sh` only appends the repo:

```bash
export PATH="${PATH}:${PROJECT_DIR}/bin"
```

Inside an image, `variant_map_for_sbayesr.sh` therefore resolves to the copy
baked at image build time. The two tests invoke it by name
(`"${test_script}.sh"`), not by path.

The branch prepends the repo `bin/` at the top of

- `tests/unit/test_variant_map_for_sbayesr.sh`
- `tests/unit/test_variant_map_sorting_validation.sh`

```bash
if [ -n "${PROJECT_DIR:-}" ] && [ -d "${PROJECT_DIR}/bin" ]; then
  export PATH="${PROJECT_DIR}/bin:${PATH}"
fi
```

That was aimed at `ibp-pgscalculator-base_version-0.6.0.new.sif`, whose baked
script still had the unquoted `-o 1.1 1.2 1.3` form. The commit message says
both tests and the full unit suite passed inside that image.

`tests/run-unit-tests.sh` on `main` still appends. An image built from a tree
that already contains `6898563` bakes the quoted form, so the baked script and
the repo script agree. They disagree again whenever `bin/variant_map_for_sbayesr.sh`
changes and the image is not rebuilt. Current image line is `docker/VERSION`
`0.8.0`; that bump dropped Nextflow and did not change this `PATH` order.

## When to reopen the branch

Use `339558d` if either of these shows up again:

- uutils `join` rejects `-o "1.1 1.2 ..."` (quoted spaces) but accepts
  `-o '1.1,1.2,...'`. Switch the four calls in
  `bin/variant_map_for_sbayesr.sh` to the comma lists above. Column order stays
  the same.
- `tests/unit/test_variant_map_for_sbayesr.sh` or
  `tests/unit/test_variant_map_sorting_validation.sh` fail inside Singularity
  with `unexpected argument '1.2'`, while the repo script looks fine. The test
  is running `/pgscalculator/bin/variant_map_for_sbayesr.sh` from the image.
  Prepend `${PROJECT_DIR}/bin` as above, or rebuild the image from the current
  tree.

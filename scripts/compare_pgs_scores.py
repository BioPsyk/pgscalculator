#!/usr/bin/env python3
"""Compare per-individual PGS across methods / pipeline versions.

Usage:
  python3 scripts/compare_pgs_scores.py name=path.gz [name=path.gz ...]

Example (GDK secure, sumstat_5667):

  NEW=/faststorage/jail/project/ibp_data_reference/tmp_pipeline_repo/pgscalculator/final_test/out_final_test/sumstats/sumstat_5667
  OLD=/faststorage/jail/project/ibp_data_reference/tmp_pipeline_repo/tmp/johanne-pgscalc-v2/out_johanne/sumstats/sumstat_5667

  python3 scripts/compare_pgs_scores.py \\
    new_sbayesr=${NEW}/scores_sbayesr.gz \\
    new_ldpred2=${NEW}/scores_ldpred2.gz \\
    old_sbayesr=${OLD}/scores.gz \\
    new_bench_sbayesr=${NEW}/bench_score_sbayesr.gz \\
    new_bench_ldpred2=${NEW}/bench_score_ldpred2.gz \\
    old_bench_sbayesr=${OLD}/bench_score.gz
"""

from __future__ import annotations

import gzip
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def die(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def mean(xs: List[float]) -> float:
    return sum(xs) / len(xs)


def sd(xs: List[float]) -> float:
    if len(xs) < 2:
        return float("nan")
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def median(xs: List[float]) -> float:
    s = sorted(xs)
    n = len(s)
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def pearson(x: List[float], y: List[float]) -> float:
    n = len(x)
    if n < 2:
        return float("nan")
    mx, my = mean(x), mean(y)
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    denx = math.sqrt(sum((a - mx) ** 2 for a in x))
    deny = math.sqrt(sum((b - my) ** 2 for b in y))
    if denx == 0.0 or deny == 0.0:
        return float("nan")
    return num / (denx * deny)


def rankdata(xs: List[float]) -> List[float]:
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = 0.5 * ((i + 1) + (j + 1))
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(x: List[float], y: List[float]) -> float:
    return pearson(rankdata(x), rankdata(y))


def zscore(xs: List[float]) -> List[float]:
    m, s = mean(xs), sd(xs)
    if s == 0.0 or math.isnan(s):
        return [0.0 for _ in xs]
    return [(v - m) / s for v in xs]


def jaccard_tail(x: List[float], y: List[float], frac: float, top: bool) -> float:
    n = len(x)
    k = max(1, int(n * frac))
    ix = sorted(range(n), key=lambda i: x[i], reverse=top)[:k]
    iy = sorted(range(n), key=lambda i: y[i], reverse=top)[:k]
    return len(set(ix) & set(iy)) / float(k)


def unique_or_mixed(vals: List[float]) -> str:
    u = sorted(set(vals))
    if not u:
        return "-"
    if len(u) == 1:
        v = u[0]
        return str(int(v)) if float(v).is_integer() else f"{v:g}"
    return f"mixed({len(u)})"


def read_score(path: Path) -> Tuple[Dict[str, float], Dict[str, Optional[float]], str]:
    with open_text(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        header = [h.lstrip("#") for h in header]
        try:
            iid_i = header.index("IID")
        except ValueError:
            die(f"No IID column in {path}; columns={header}")
        score_col = None
        for cand in ("SCORE_SUM", "SCORE1_SUM"):
            if cand in header:
                score_col = cand
                break
        if score_col is None:
            die(f"No SCORE_SUM/SCORE1_SUM in {path}; columns={header}")
        score_i = header.index(score_col)
        allele_i = header.index("ALLELE_CT") if "ALLELE_CT" in header else None
        nvar_i = header.index("N_VARIANTS") if "N_VARIANTS" in header else None

        scores: Dict[str, float] = {}
        alleles: List[float] = []
        nvars: List[float] = []
        for line in fh:
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            iid = cols[iid_i]
            scores[iid] = float(cols[score_i])
            if allele_i is not None and cols[allele_i] != "":
                alleles.append(float(cols[allele_i]))
            if nvar_i is not None and cols[nvar_i] != "":
                nvars.append(float(cols[nvar_i]))

    meta = {
        "allele_ct": unique_or_mixed(alleles) if alleles else "-",
        "n_variants": unique_or_mixed(nvars) if nvars else "-",
        "score_col": score_col,
    }
    return scores, meta, score_col


def main(argv: List[str]) -> int:
    if not argv:
        print(__doc__)
        return 2

    labeled: List[Tuple[str, Path]] = []
    for a in argv:
        if "=" not in a:
            die(f"Expected name=path.gz, got: {a}")
        name, path_s = a.split("=", 1)
        if not name:
            die(f"Empty label in: {a}")
        path = Path(path_s)
        if not path.exists():
            die(f"Missing file: {path}")
        labeled.append((name, path))

    data: Dict[str, Dict[str, float]] = {}
    metas: Dict[str, dict] = {}
    for name, path in labeled:
        if name in data:
            die(f"Duplicate label: {name}")
        scores, meta, score_col = read_score(path)
        vals = list(scores.values())
        data[name] = scores
        metas[name] = {
            "path": str(path.resolve()),
            "score_col": score_col,
            "n": len(vals),
            "mean": mean(vals),
            "sd": sd(vals),
            "median": median(vals),
            "allele_ct": meta["allele_ct"],
            "n_variants": meta["n_variants"],
        }

    print("=" * 80)
    print("PGS score comparison")
    print("=" * 80)
    print()
    print("Per-file summary")
    print(f"{'label':<22} {'n':>8} {'mean':>10} {'sd':>10} {'median':>10} "
          f"{'ALLELE_CT':>12} {'N_VARIANTS':>12}")
    for name, _ in labeled:
        m = metas[name]
        print(f"{name:<22} {m['n']:8d} {m['mean']:10.4f} {m['sd']:10.4f} {m['median']:10.4f} "
              f"{str(m['allele_ct']):>12} {str(m['n_variants']):>12}")

    print("\nPaths:")
    for name, _ in labeled:
        m = metas[name]
        print(f"  {name:<20} {m['path']}  [{m['score_col']}]")

    labels = [n for n, _ in labeled]
    common = set(data[labels[0]])
    for n in labels[1:]:
        common &= set(data[n])
    common_iids = sorted(common)
    print(f"\nCommon IIDs across all inputs: {len(common_iids)}")
    if len(common_iids) < 3:
        die("Need >= 3 overlapping IIDs for correlations")

    # Pairwise metrics
    print("\nPairwise metrics (intersection of each pair):")
    print(f"{'a':<20} {'b':<20} {'n':>8} {'pearson':>9} {'spearman':>9} "
          f"{'mean|dz|':>10} {'top10':>8} {'bot10':>8}")

    rows = []
    for i, a in enumerate(labels):
        for b in labels[i + 1 :]:
            iids = sorted(set(data[a]) & set(data[b]))
            x = [data[a][k] for k in iids]
            y = [data[b][k] for k in iids]
            r = pearson(x, y)
            rho = spearman(x, y)
            zx, zy = zscore(x), zscore(y)
            mad_z = mean([abs(u - v) for u, v in zip(zx, zy)])
            top = jaccard_tail(x, y, 0.10, top=True)
            bot = jaccard_tail(x, y, 0.10, top=False)
            rows.append((a, b, len(iids), r, rho, mad_z, top, bot))
            print(f"{a:<20} {b:<20} {len(iids):8d} {r:9.4f} {rho:9.4f} "
                  f"{mad_z:10.4f} {top:8.4f} {bot:8.4f}")

    # Full Pearson matrix on all-common IIDs
    print("\nPearson r on IIDs common to ALL files:")
    mat = {n: [data[n][k] for k in common_iids] for n in labels}
    header = "".join(f"{n:>14}" for n in labels)
    print(f"{'':>20}{header}")
    for a in labels:
        cells = "".join(f"{pearson(mat[a], mat[b]):14.4f}" for b in labels)
        print(f"{a:>20}{cells}")

    print("\nInterpretation hints")
    print("- new_sbayesr vs old_sbayesr: expect Pearson ≈ 1.0 (known-good reference)")
    print("- new_ldpred2 vs *_sbayesr: moderate-high positive r is typical; absolute scales differ")
    print("- ALLELE_CT / N_VARIANTS differ when LD-reference variant sets differ (expected)")
    print("- mean|dz| near 0 + high top10/bot10 ⇒ similar ranking after z-scoring")
    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

#!/usr/bin/env python3
"""Pearson and Spearman correlations of PGS scores, split by owner.

Compares, for each sumstat:
  - previous sBayesR (out_all/scores.gz) vs new sBayesR (out_all_3/scores_sbayesr.gz)
  - new sBayesR vs new LDpred2 (out_all_3/scores_ldpred2.gz)

Scores are matched on IID. The correlated column is SCORE_SUM
(SCORE1_SUM is accepted).

Example, from the directory that contains out_all and out_all_3:

  python3 /path/to/compare_score_correlations_by_owner.py \\
    --old-root /data/infrastructure/genetics/2026_prs_to_distribute/out_all \\
    --new-root /data/infrastructure/genetics/2026_prs_to_distribute/out_all_3 \\
    --out-dir 2026-11-15-sumstat-compare
"""

from __future__ import annotations

import argparse
import gzip
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


OWNERS: Dict[str, List[str]] = {
    "Liam": [
        "sumstat_5802",
        "sumstat_589",
        "sumstat_3116",
        "sumstat_27",
    ],
    "Kajsa": [
        "sumstat_3073",
        "sumstat_5800",
        "sumstat_5809",
        "sumstat_5808",
        "sumstat_FG735",
        "sumstat_FU559",
        "sumstat_5810",
        "sumstat_5368",
        "sumstat_805",
        "sumstat_5676",
        "sumstat_5755",
        "sumstat_5811",
    ],
    "Maria": [
        "sumstat_5710",
        "sumstat_5805",
        "sumstat_5667",
        "sumstat_3012",
        "sumstat_3035",
        "sumstat_851",
        "sumstat_5411",
        "sumstat_3023",
        "sumstat_3024",
        "sumstat_3025",
        "sumstat_5658",
        "sumstat_812",
        "sumstat_22",
        "sumstat_5630",
        "sumstat_5636",
        "sumstat_5669",
        "sumstat_5670",
        "sumstat_5688",
        "sumstat_5368",
        "sumstat_5553",
        "sumstat_3106",
        "sumstat_5554",
        "sumstat_5389",
        "sumstat_5419",
    ],
}

COLUMNS = [
    "owner",
    "sumstat",
    "n_old_sbayesr",
    "n_new_sbayesr",
    "n_overlap_sbayesr",
    "pearson_old_vs_new_sbayesr",
    "spearman_old_vs_new_sbayesr",
    "n_ldpred2",
    "n_overlap_methods",
    "pearson_sbayesr_vs_ldpred2",
    "spearman_sbayesr_vs_ldpred2",
    "note",
]


def dedupe(ids: Sequence[str]) -> List[str]:
    seen = set()
    out: List[str] = []
    for sid in ids:
        if sid in seen:
            continue
        seen.add(sid)
        out.append(sid)
    return out


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("rt")


def read_scores(path: Path) -> Tuple[Optional[Dict[str, float]], str]:
    """Return IID -> SCORE_SUM, or (None, reason) when the file cannot be used."""
    if not path.is_file():
        return None, "missing"
    try:
        with open_text(path) as fh:
            header_line = fh.readline()
            if not header_line:
                return None, "empty"
            header = [h.lstrip("#") for h in header_line.rstrip("\n").split("\t")]
            if "IID" not in header:
                return None, "no_IID_column"
            score_name = next((c for c in ("SCORE_SUM", "SCORE1_SUM") if c in header), None)
            if score_name is None:
                return None, "no_SCORE_SUM_column"
            iid_i = header.index("IID")
            score_i = header.index(score_name)
            scores: Dict[str, float] = {}
            for line in fh:
                if not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if score_i >= len(cols) or cols[score_i] in ("", "NA"):
                    continue
                scores[cols[iid_i]] = float(cols[score_i])
    except OSError as exc:
        return None, f"read_error:{exc}"
    if not scores:
        return None, "no_score_rows"
    return scores, "ok"


def pearson(x: List[float], y: List[float]) -> float:
    n = len(x)
    if n < 3:
        return float("nan")
    mx = sum(x) / n
    my = sum(y) / n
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
    n = len(xs)
    while i < n:
        j = i
        while j + 1 < n and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = 0.5 * ((i + 1) + (j + 1))
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(x: List[float], y: List[float]) -> float:
    return pearson(rankdata(x), rankdata(y))


def correlate(a: Optional[Dict[str, float]], b: Optional[Dict[str, float]]) -> Tuple[str, str, str]:
    if a is None or b is None:
        return "", "", ""
    iids = [k for k in a.keys() if k in b]
    if len(iids) < 3:
        return str(len(iids)), "", ""
    x = [a[k] for k in iids]
    y = [b[k] for k in iids]
    r = pearson(x, y)
    rho = spearman(x, y)
    return (
        str(len(iids)),
        "" if math.isnan(r) else f"{r:.6f}",
        "" if math.isnan(rho) else f"{rho:.6f}",
    )


def first_existing(directory: Path, names: Sequence[str]) -> Optional[Path]:
    for name in names:
        path = directory / name
        if path.is_file():
            return path
    return directory / names[0]


def fmt_n(scores: Optional[Dict[str, float]]) -> str:
    return "" if scores is None else str(len(scores))


def one_row(owner: str, sid: str, old_root: Path, new_root: Path) -> Dict[str, str]:
    old_dir = old_root / "sumstats" / sid
    new_dir = new_root / "sumstats" / sid
    old_path = first_existing(old_dir, ("scores.gz", "scores_sbayesr.gz"))
    new_sb_path = first_existing(new_dir, ("scores_sbayesr.gz", "scores.gz"))
    new_ld_path = new_dir / "scores_ldpred2.gz"

    old_scores, old_status = read_scores(old_path)
    new_sb, new_sb_status = read_scores(new_sb_path)
    new_ld, new_ld_status = read_scores(new_ld_path)

    n_ov_sb, r_sb, rho_sb = correlate(old_scores, new_sb)
    n_ov_ld, r_ld, rho_ld = correlate(new_sb, new_ld)

    notes: List[str] = []
    if old_status != "ok":
        notes.append(f"old_sbayesr:{old_status}")
    if new_sb_status != "ok":
        notes.append(f"new_sbayesr:{new_sb_status}")
    if new_ld_status != "ok":
        notes.append(f"ldpred2:{new_ld_status}")

    return {
        "owner": owner,
        "sumstat": sid,
        "n_old_sbayesr": fmt_n(old_scores),
        "n_new_sbayesr": fmt_n(new_sb),
        "n_overlap_sbayesr": n_ov_sb,
        "pearson_old_vs_new_sbayesr": r_sb,
        "spearman_old_vs_new_sbayesr": rho_sb,
        "n_ldpred2": fmt_n(new_ld),
        "n_overlap_methods": n_ov_ld,
        "pearson_sbayesr_vs_ldpred2": r_ld,
        "spearman_sbayesr_vs_ldpred2": rho_ld,
        "note": ";".join(notes),
    }


def write_tsv(path: Path, rows: Sequence[Dict[str, str]]) -> None:
    with path.open("w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            fh.write("\t".join(row[c] for c in COLUMNS) + "\n")


def cell(value: str, width: int) -> str:
    text = value if value else "-"
    return f"{text:>{width}}"


def print_table(owner: str, rows: Sequence[Dict[str, str]]) -> None:
    print(f"\n{owner}")
    header = (
        f"{'sumstat':<16}"
        f"{'n_old':>8}{'n_new':>8}{'n_ov':>8}{'r_old_new':>12}{'rho_old_new':>12}"
        f"{'n_ldp':>8}{'n_ov':>8}{'r_sb_ldp':>12}{'rho_sb_ldp':>12}  note"
    )
    print(header)
    for row in rows:
        print(
            f"{row['sumstat']:<16}"
            f"{cell(row['n_old_sbayesr'], 8)}{cell(row['n_new_sbayesr'], 8)}"
            f"{cell(row['n_overlap_sbayesr'], 8)}"
            f"{cell(row['pearson_old_vs_new_sbayesr'], 12)}"
            f"{cell(row['spearman_old_vs_new_sbayesr'], 12)}"
            f"{cell(row['n_ldpred2'], 8)}{cell(row['n_overlap_methods'], 8)}"
            f"{cell(row['pearson_sbayesr_vs_ldpred2'], 12)}"
            f"{cell(row['spearman_sbayesr_vs_ldpred2'], 12)}"
            f"  {row['note']}"
        )


def main(argv: List[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--old-root",
        type=Path,
        default=Path("/data/infrastructure/genetics/2026_prs_to_distribute/out_all"),
        help="Previous run root (contains sumstats/)",
    )
    parser.add_argument(
        "--new-root",
        type=Path,
        default=Path("/data/infrastructure/genetics/2026_prs_to_distribute/out_all_3"),
        help="New run root (contains sumstats/)",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("2026-11-15-sumstat-compare"),
        help="Directory for the TSV tables",
    )
    args = parser.parse_args(argv)

    if not (args.old_root / "sumstats").is_dir():
        print(f"ERROR: missing {args.old_root / 'sumstats'}", file=sys.stderr)
        return 1
    if not (args.new_root / "sumstats").is_dir():
        print(f"ERROR: missing {args.new_root / 'sumstats'}", file=sys.stderr)
        return 1

    args.out_dir.mkdir(parents=True, exist_ok=True)
    all_rows: List[Dict[str, str]] = []
    print("r_old_new  = Pearson of SCORE_SUM, old sBayesR vs new sBayesR")
    print("r_sb_ldp   = Pearson of SCORE_SUM, new sBayesR vs new LDpred2")
    print("rho_*      = Spearman of the same pairs")
    for owner, ids in OWNERS.items():
        rows = [one_row(owner, sid, args.old_root, args.new_root) for sid in dedupe(ids)]
        all_rows.extend(rows)
        print_table(owner, rows)
        out_path = args.out_dir / f"score_corr_{owner}.tsv"
        write_tsv(out_path, rows)
        print(f"wrote {out_path}")

    combined = args.out_dir / "score_corr_all.tsv"
    write_tsv(combined, all_rows)
    print(f"\nwrote {combined}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

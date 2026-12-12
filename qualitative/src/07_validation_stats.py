"""Human-LLM agreement on the held-out validation split (run after the human coder fills the workbooks).

Inputs  validation/val_<codebook>_coding.xlsx   (human, first pass; blank = 0)
        validation/recode_<codebook>.xlsx       (human, second pass >= 14 days later; optional)
        outputs/labels_<codebook>.csv           (LLM majority labels, from src/05_aggregate.py)
Output  outputs/validation_<codebook>.csv  per code:
          n, human prevalence, LLM prevalence, percent agreement, Cohen's kappa with 95% bootstrap CI,
          PABAK, Gwet's AC1, intra-coder kappa (if re-coding is present), adopted (kappa >= .60)
Decision rule (specified in advance in README): a code is adopted for LLM-coded analysis if
  human-LLM kappa >= .60 (Choksi et al., 2024; McHugh, 2012). Codes below .60 are flagged and are
  either (a) reported only descriptively with a caveat, or (b) coded by the human for all units.
  When a code has fewer than 10 positives in the validation split, kappa is unstable; we report AC1
  and percent agreement alongside it and flag the code as 'sparse'.

Usage: uv run python src/07_validation_stats.py --codebook reflections \
           [--human validation/val_reflections_SL.csv] [--recode PATH] [--coder2 PATH]
       --human / --recode / --coder2 accept the coding app's CSV export or the Excel workbook.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score

HERE = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(11)


def read_human(path: Path, codes: list[str]) -> pd.DataFrame:
    """Read human codes from the coding app's CSV export or from the Excel workbook."""
    d = pd.read_csv(path) if path.suffix == ".csv" else pd.read_excel(path, sheet_name="coding")
    d = d.set_index("unit_id")[codes]
    d = d.fillna(0)
    if not d.index.is_unique or not d.isin([0, 1]).all().all():
        raise ValueError("Expected unique units and binary labels")
    return d.astype(int)


def kappa(a: np.ndarray, b: np.ndarray) -> float:
    if len(set(a)) == 1 and len(set(b)) == 1:
        return np.nan if a[0] == b[0] else 0.0
    return float(cohen_kappa_score(a, b))


def ac1(a: np.ndarray, b: np.ndarray) -> float:
    po = float((a == b).mean())
    pi = (a.mean() + b.mean()) / 2
    pe = 2 * pi * (1 - pi)
    return 1.0 if pe == 1 else (po - pe) / (1 - pe)


def boot_ci(a, b, participants, n=2000):
    """Resample whole participants. Identical constant margins give undefined kappa."""
    _, groups = np.unique(participants, return_inverse=True)
    size = groups.max() + 1
    weights = RNG.multinomial(size, np.ones(size) / size, size=n)
    def totals(x):
        return weights @ np.bincount(groups, weights=x)
    total = totals(np.ones_like(a))
    ha, mb = totals(a), totals(b)
    expected = ha * (total - mb) + mb * (total - ha)
    valid = expected > 0
    ks = 1 - (totals(a != b) * total)[valid] / expected[valid]
    if not len(ks):
        return np.nan, np.nan, 0
    lo, hi = np.percentile(ks, [2.5, 97.5])
    return lo, hi, len(ks)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--codebook", choices=["turns", "reflections"], required=True)
    ap.add_argument("--human", default=None)
    ap.add_argument("--recode", default=None)
    ap.add_argument("--coder2", default=None, help="second human coder (CSV or xlsx) for inter-coder agreement")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    cb = json.loads((HERE / "codebook" / f"codebook_{args.codebook}.json").read_text())
    codes = [c["id"] for c in cb["codes"]]
    hpath = Path(args.human) if args.human else HERE / "validation" / f"val_{args.codebook}_coding.xlsx"
    human = read_human(hpath, codes)
    if human.to_numpy().sum() == 0:
        raise SystemExit(f"{hpath} has no codes entered yet. Fill it in first.")
    units = pd.read_csv(HERE / "data" / f"{args.codebook}.csv")
    split = pd.read_csv(HERE / "data/sessions.csv")
    expected = units.merge(split.query("split == 'val'")[["participant_no", "task_type"]],
                           on=["participant_no", "task_type"], validate="m:1").set_index("unit_id")
    if set(human.index) != set(expected.index):
        raise ValueError("Expected exactly the blind validation units")
    participants = expected.loc[human.index, "participant_no"].to_numpy()
    llm = pd.read_csv(HERE / "outputs" / f"labels_{args.codebook}.csv", index_col=0)[codes].reindex(human.index)
    assert llm.notna().all().all(), "some validation units have no LLM labels"

    recode = None
    rpath = Path(args.recode) if args.recode else HERE / "validation" / f"recode_{args.codebook}.xlsx"
    if rpath.exists():
        r = read_human(rpath, codes)
        if r.to_numpy().sum() > 0:
            recode = r

    coder2 = None
    if args.coder2:
        coder2 = read_human(Path(args.coder2), codes)
        coder2 = coder2[coder2.index.isin(human.index)]

    rows = []
    for c in codes:
        h, m = human[c].to_numpy(), llm[c].to_numpy().astype(int)
        lo, hi, valid = boot_ci(h, m, participants)
        k = kappa(h, m)
        row = dict(
            code=c, n=len(h), human_pos=int(h.sum()), llm_pos=int(m.sum()),
            pct_agree=float((h == m).mean()), kappa=k, kappa_lo=lo, kappa_hi=hi, bootstrap_defined=valid,
            pabak=2 * float((h == m).mean()) - 1, ac1=ac1(h, m),
            sparse=bool(min(h.sum(), m.sum()) < 10), adopted=bool(k >= 0.60),
        )
        if recode is not None:
            a = human.loc[recode.index, c].to_numpy()
            row["intra_kappa"] = kappa(a, recode[c].to_numpy())
        if coder2 is not None:
            a, b = human.loc[coder2.index, c].to_numpy(), coder2[c].to_numpy()
            row["inter_n"] = len(b); row["inter_kappa"] = kappa(a, b); row["inter_ac1"] = ac1(a, b)
            row["coder2_llm_kappa"] = kappa(b, llm.loc[coder2.index, c].to_numpy().astype(int))
        rows.append(row)
    res = pd.DataFrame(rows)
    out = Path(args.out) if args.out else HERE / "outputs" / f"validation_{args.codebook}.csv"
    res.to_csv(out, index=False)
    pd.set_option("display.width", 200)
    print(res.round(3).to_string(index=False))
    print(f"\nmean kappa {res.kappa.mean():.3f}; adopted {res.adopted.sum()}/{len(res)}")


if __name__ == "__main__":
    main()

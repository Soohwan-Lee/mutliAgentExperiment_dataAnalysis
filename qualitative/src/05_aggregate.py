"""Aggregate cached LLM codings into label matrices and reliability statistics.

For a codebook version it reads outputs/llm_raw/<codebook>_v<ver>/<run>/*.json and writes
  outputs/labels_<codebook>.csv          majority label (>= 2 of 3 runs of the primary model) per unit x code
  outputs/runs_<codebook>.csv            long table: unit x run x code (0/1) + evidence span
  outputs/reliability_runs_<codebook>.csv  per-code prevalence, run-to-run Krippendorff's alpha,
                                         pairwise mean Cohen's kappa, and (if present) agreement of the
                                         majority label with the second model
  outputs/evidence_check_<codebook>.csv  evidence spans that are not verbatim substrings of the unit text

Usage: uv run python src/05_aggregate.py --codebook turns [--runs run1 run2 run3] [--second gpt55_run1]
"""
from __future__ import annotations

import argparse
import itertools
import json
import re
from pathlib import Path

import krippendorff
import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score

HERE = Path(__file__).resolve().parents[1]


def norm(s: str) -> str:
    s = s.lower().replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"')
    s = re.sub(r"[^a-z0-9' ]+", " ", s)
    return " ".join(s.split())


def unit_texts(codebook: str) -> dict[str, str]:
    if codebook == "turns":
        t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
        return dict(zip(t.unit_id, t.text))
    r = pd.read_csv(HERE / "data" / "reflections.csv").fillna("")
    cols = ["q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]
    return {u: " ".join(row) for u, row in zip(r.unit_id, r[cols].values.tolist())}


def load_run(d: Path, codes: list[str]) -> pd.DataFrame:
    rows = []
    for f in sorted(d.glob("*.json")):
        j = json.loads(f.read_text())
        applied = j["result"]["applied"]
        got = {a["code"]: a["evidence"] for a in applied}
        for c in codes:
            rows.append(dict(unit_id=f.stem, code=c, value=int(c in got), evidence=got.get(c, "")))
    return pd.DataFrame(rows)


def kappa_safe(a, b) -> float:
    a, b = np.asarray(a), np.asarray(b)
    if (a == a[0]).all() and (b == b[0]).all():
        return 1.0 if (a == b).all() else 0.0
    return float(cohen_kappa_score(a, b))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--codebook", choices=["turns", "reflections"], required=True)
    ap.add_argument("--version", default=None)
    ap.add_argument("--runs", nargs="+", default=["run1", "run2", "run3"])
    ap.add_argument("--second", default=None, help="folder name of a second-model run, e.g. gpt55_run1")
    args = ap.parse_args()

    cb = json.loads((HERE / "codebook" / f"codebook_{args.codebook}.json").read_text())
    ver = args.version or cb["version"]
    codes = [c["id"] for c in cb["codes"]]
    base = HERE / "outputs" / "llm_raw" / f"{args.codebook}_v{ver}"
    runs = [r for r in args.runs if (base / r).exists()]
    long = pd.concat([load_run(base / r, codes).assign(run=r) for r in runs])
    units = sorted(set.intersection(*[set(long[long.run == r].unit_id) for r in runs]))
    long = long[long.unit_id.isin(units)]
    long.to_csv(HERE / "outputs" / f"runs_{args.codebook}.csv", index=False)

    wide = long.pivot_table(index=["unit_id", "code"], columns="run", values="value").reset_index()
    need = (len(runs) // 2) + 1
    wide["label"] = (wide[runs].sum(axis=1) >= need).astype(int)
    labels = wide.pivot(index="unit_id", columns="code", values="label")[codes]
    labels.to_csv(HERE / "outputs" / f"labels_{args.codebook}.csv")

    second = None
    if args.second and (base / args.second).exists():
        second = load_run(base / args.second, codes).pivot(index="unit_id", columns="code", values="value")
        second = second.reindex(index=labels.index)[codes]

    rel = []
    for c in codes:
        m = wide[wide.code == c][runs].to_numpy().T  # runs x units
        row = dict(code=c, n_units=len(units), prevalence=float(labels[c].mean()), n_positive=int(labels[c].sum()))
        if len(runs) > 1:
            row["alpha_runs"] = (
                float(krippendorff.alpha(reliability_data=m, level_of_measurement="nominal"))
                if m.std() > 0 else 1.0
            )
            row["kappa_runs_mean"] = float(np.mean([kappa_safe(m[i], m[j]) for i, j in itertools.combinations(range(len(runs)), 2)]))
            row["pct_units_unanimous"] = float((m.min(0) == m.max(0)).mean())
        if second is not None:
            ok = second[c].notna()
            row["kappa_vs_second_model"] = kappa_safe(labels[c][ok], second[c][ok].astype(int))
            row["second_prevalence"] = float(second[c][ok].mean())
        rel.append(row)
    rel = pd.DataFrame(rel)
    rel.to_csv(HERE / "outputs" / f"reliability_runs_{args.codebook}.csv", index=False)

    # Evidence spans must be verbatim (up to case and punctuation).
    texts = unit_texts(args.codebook)
    ev = long[(long.value == 1)].copy()
    ev["verbatim"] = [norm(e) in norm(texts.get(u, "")) if e else False for u, e in zip(ev.unit_id, ev.evidence)]
    ev[~ev.verbatim].to_csv(HERE / "outputs" / f"evidence_check_{args.codebook}.csv", index=False)
    (HERE / "outputs" / f"verbatim_{args.codebook}.json").write_text(
        json.dumps({"n": int(len(ev)), "rate": float(ev.verbatim.mean()), "runs": runs, "second": args.second}))

    pd.set_option("display.width", 200)
    print(f"{args.codebook} v{ver}: {len(units)} units, runs={runs}")
    print(rel.round(3).to_string(index=False))
    print(f"evidence spans verbatim: {ev.verbatim.mean():.3f} ({(~ev.verbatim).sum()} not verbatim of {len(ev)})")


if __name__ == "__main__":
    main()

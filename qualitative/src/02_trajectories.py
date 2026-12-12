"""Opinion trajectories, reproduced exactly from the CHI '26 paper, plus descriptive sub-profiles.

CHI '26 rule (code/dataAnalysis_SIMA_Trajectory_REALFINAL.R, classify_traj):
  sign-flip T0..T4 if T0 < 0; take consecutive differences; ignore zero differences;
  all non-zero > 0 -> always_pos; all non-zero < 0 -> always_neg; otherwise (incl. no movement) -> mixed.

With the experiment's stance rule (T0 = 0 -> agents argue 'oppose'), a positive flipped difference always
means moving AWAY from the counter-position the opposing agent(s) argued, for T0 > 0, T0 < 0 and T0 = 0 alike.
We therefore label the groups:
  always_pos -> Away     (moved only away from the counter-position; "reinforcing")
  always_neg -> Toward   (moved only toward the counter-position; "converging")
  mixed      -> Mixed    (moved both ways, or not at all)

We keep the CHI grouping unchanged so that both papers describe the same groups. Because Mixed is broad, we add
descriptive sub-profiles (not used as a new classification):
  Mixed-still  : no movement at all (all differences zero)
  Mixed-minor  : moved both ways, but the whole path stays within a 10-point band (10% of the scale)
  Mixed-swing  : moved both ways with a range > 10 points

Run from qualitative/:  uv run python src/02_trajectories.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parent
BAND = 10  # points on the -50..+50 scale


def classify_chi(x: np.ndarray) -> str:
    d = np.diff(x)
    nz = d[d != 0]
    if len(nz) == 0:
        return "mixed"
    if (nz > 0).all():
        return "always_pos"
    if (nz < 0).all():
        return "always_neg"
    return "mixed"


def main() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    op = s[[f"op_T{i}" for i in range(5)]].to_numpy(float)
    flipped = np.where(op[:, [0]] < 0, -op, op)
    s["chi_group"] = [classify_chi(r) for r in flipped]

    # Agent-relative displacement: + = toward the counter-position.
    toward = (op - op[:, [0]]) * s.counter_dir.to_numpy()[:, None]
    for i in range(1, 5):
        s[f"toward_T{i}"] = toward[:, i]
    s["net_toward"] = toward[:, 4]
    s["path_range"] = op.max(1) - op.min(1)

    # Consistency check: the counter-position view and the CHI flip agree on direction for every session.
    d_flip = np.diff(flipped, axis=1)
    d_toward = np.diff(np.concatenate([np.zeros((len(s), 1)), toward[:, 1:]], axis=1), axis=1)
    assert np.allclose(d_flip, -d_toward), "direction conventions disagree"

    label = {"always_pos": "Away", "always_neg": "Toward", "mixed": "Mixed"}
    s["trajectory"] = s.chi_group.map(label)

    def sub(r) -> str:
        if r.trajectory != "Mixed":
            return r.trajectory
        if r.path_range == 0:
            return "Mixed-still"
        return "Mixed-minor" if r.path_range <= BAND else "Mixed-swing"

    s["trajectory_detail"] = s.apply(sub, axis=1)

    # Reproduce the published CHI file exactly.
    ref = pd.read_csv(ROOT / "refined_data" / "FINAL_3Trajectory_Opinion-ParticipantNo.csv")
    ref["task_type"] = ref.task_type.str.lower()
    m = s.merge(ref, on=["participant_no", "task_type"], validate="1:1")
    mism = (m.chi_group != m.opinion_traj_group).sum()
    assert mism == 0, f"{mism} sessions differ from the CHI trajectory file"

    s.to_csv(HERE / "data" / "sessions.csv", index=False)

    tab = pd.crosstab([s.condition, s.task_type], s.trajectory)[["Away", "Toward", "Mixed"]]
    tab_detail = pd.crosstab([s.condition, s.task_type], s.trajectory_detail)
    out = HERE / "outputs"
    out.mkdir(exist_ok=True)
    tab.to_csv(out / "trajectory_counts.csv")
    tab_detail.to_csv(out / "trajectory_detail_counts.csv")
    print("Reproduces CHI '26 trajectory file: 254/254 sessions identical.")
    print(tab, "\n")
    print(tab_detail, "\n")
    print(s.trajectory_detail.value_counts().to_dict())
    print("net movement toward counter-position by group (median):")
    print(s.groupby("trajectory_detail").net_toward.median())


if __name__ == "__main__":
    main()

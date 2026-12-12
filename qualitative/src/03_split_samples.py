"""Split the 254 sessions into codebook-development, held-out validation, and remaining sets.

The unit of coding is a participant x task session, so a session's reflection and its four chat
turns always fall in the same set.

  dev  (64 sessions, 56 participants): stratified by condition x task type x trajectory (CHI groups);
                                       read by the researcher to build the codebooks; used for prompt tuning.
  val  (64 sessions, 32 participants): participant-disjoint from dev. Drawn by sampling 32 participants
                                       with zero sessions in dev, stratified by condition
                                       (Diffusion 11, Majority 11, Minority 10), assigning both of their
                                       tasks to val. Held out for blind human coding; never read during
                                       codebook or prompt development and never quoted in the manuscript.
  rest (126 sessions)                : coded by the LLM only.

Run from qualitative/:  uv run python src/03_split_samples.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
SEED = 20261212
VAL_ALLOC = {"Diffusion": 11, "Majority": 11, "Minority": 10}


def main() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    prev_dev = None
    if "split" in s.columns:
        prev_dev = set(
            tuple(x)
            for x in s[s["split"] == "dev"][["participant_no", "task_type"]].itertuples(index=False, name=None)
        )

    rng = np.random.default_rng(SEED)
    s["stratum"] = s.condition + "|" + s.task_type + "|" + s.trajectory
    split = pd.Series("rest", index=s.index)
    # Preserve the exact dev allocation from v1.1 codebook development.
    carry_dev = 0.0
    for _, idx in s.groupby("stratum").groups.items():
        idx = rng.permutation(list(idx))
        want = len(idx) / 4
        n_dev = int(np.floor(want + carry_dev + 0.5))
        carry_dev += want - n_dev
        split.loc[idx[:n_dev]] = "dev"

    if prev_dev is not None:
        new_dev = set(
            tuple(x)
            for x in s[split == "dev"][["participant_no", "task_type"]].itertuples(index=False, name=None)
        )
        assert new_dev == prev_dev, "dev split changed unexpectedly!"

    # Sample participant-disjoint validation set from participants with zero sessions in dev.
    dev_p = set(s.loc[split == "dev", "participant_no"])
    non_dev = (
        s[~s.participant_no.isin(dev_p)]
        .drop_duplicates("participant_no")[["participant_no", "condition"]]
        .sort_values("participant_no")
    )
    rng_val = np.random.default_rng(SEED)
    val_p: set[int] = set()
    for cond, n_want in VAL_ALLOC.items():
        pool = non_dev[non_dev.condition == cond].participant_no.to_numpy()
        chosen = rng_val.choice(pool, size=n_want, replace=False)
        val_p.update(int(x) for x in chosen)
    split.loc[s.participant_no.isin(val_p)] = "val"

    assert (split == "dev").sum() == 64
    assert (split == "val").sum() == 64
    assert (split == "rest").sum() == 126
    val_p_check = set(s.loc[split == "val", "participant_no"])
    assert len(dev_p & val_p_check) == 0, "participant overlap between dev and val!"

    s["split"] = split
    s.drop(columns="stratum").to_csv(HERE / "data" / "sessions.csv", index=False)
    print(s.split.value_counts().to_dict())
    print(f"dev participants: {len(dev_p)}, val participants: {len(val_p_check)}, overlap: {len(dev_p & val_p_check)}")
    print(pd.crosstab([s.condition, s.task_type], [s.split]))
    print(pd.crosstab(s.trajectory, s.split))


if __name__ == "__main__":
    main()

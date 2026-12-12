"""Split the 254 sessions into codebook-development, held-out validation, and remaining sets.

The unit is a participant x task session, so a session's reflection and its four chat turns
always fall in the same set. Stratified by condition x task type x trajectory (CHI groups).

  dev  (~25%, 64 sessions): read by the researcher to build the codebooks; used for prompt tuning.
  val  (~25%, 64 sessions): held out. Coded blind by the human coder; never shown during
                            codebook or prompt development. Used only to estimate human-LLM agreement.
  rest (126 sessions)     : coded by the LLM only.

Run from qualitative/:  uv run python src/03_split_samples.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
SEED = 20261212


def main() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    rng = np.random.default_rng(SEED)
    s["stratum"] = s.condition + "|" + s.task_type + "|" + s.trajectory
    split = pd.Series("rest", index=s.index)
    # Allocate per stratum: round(n/4) to dev and to val, with a running remainder so totals hit 64/64.
    carry_dev = carry_val = 0.0
    for _, idx in s.groupby("stratum").groups.items():
        idx = rng.permutation(list(idx))
        want = len(idx) / 4
        n_dev = int(np.floor(want + carry_dev + 0.5)); carry_dev += want - n_dev
        n_val = int(np.floor(want + carry_val + 0.5)); carry_val += want - n_val
        split.loc[idx[:n_dev]] = "dev"
        split.loc[idx[n_dev:n_dev + n_val]] = "val"
    s["split"] = split
    s.drop(columns="stratum").to_csv(HERE / "data" / "sessions.csv", index=False)
    print(s.split.value_counts().to_dict())
    print(pd.crosstab([s.condition, s.task_type], [s.split]))
    print(pd.crosstab(s.trajectory, s.split))


if __name__ == "__main__":
    main()

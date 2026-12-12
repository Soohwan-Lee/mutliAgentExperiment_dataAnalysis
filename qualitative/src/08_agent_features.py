"""Computational measures of agent behaviour per session (no LLM involved).

For every session (participant x task) we compute, from the 12 agent messages:
  self_repetition   mean TF-IDF cosine similarity between an agent's message and the same agent's
                    message in the previous cycle (cycles 2-4; higher = the agent repeats itself)
  cross_similarity  mean pairwise TF-IDF cosine similarity among the three agents within a cycle
                    (higher = the agents sound alike)
  peer_reference    share of agent messages that cite another agent ("As Agent 1 noted", "Agent 3's point")
  agree_opener      share of agent messages opening with an agreement formula ("I agree", "That's a valid point", ...)
  agree_opener_opposing  share of messages from agents currently opposing the participant that nonetheless
                    open with an agreement formula (a mixed signal: polite agreement + counter-argument)
Output: data/agent_features.csv

Run from qualitative/:  uv run python src/08_agent_features.py
"""
from __future__ import annotations

import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity

HERE = Path(__file__).resolve().parents[1]
AGREE = re.compile(
    r"^\s*(?:i\s+(?:completely\s+|fully\s+|totally\s+)?agree|that'?s\s+(?:a\s+)?(?:valid|fair|good|great)\s+point"
    r"|fair\s+point|good\s+point|great\s+point|exactly|absolutely|you'?re\s+(?:right|correct))",
    re.I,
)
PEER = re.compile(r"agent\s*[123]", re.I)


def main() -> None:
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    long = []
    for r in t.itertuples():
        opp = set(int(x) for x in str(r.opposing_agents_this_cycle).split(","))
        for a in (1, 2, 3):
            long.append(dict(participant_no=r.participant_no, task_type=r.task_type, condition=r.condition,
                             cycle=r.cycle, agent=a, text=getattr(r, f"reply_agent{a}"), opposing=a in opp))
    m = pd.DataFrame(long)
    m = m[m.text.str.len() > 0].reset_index(drop=True)
    vec = TfidfVectorizer(stop_words="english", ngram_range=(1, 2), min_df=2, sublinear_tf=True)
    X = vec.fit_transform(m.text)
    m["row"] = np.arange(len(m))

    rows = []
    for (p, task), d in m.groupby(["participant_no", "task_type"]):
        self_sims, cross_sims = [], []
        for a, da in d.groupby("agent"):
            da = da.sort_values("cycle")
            for prev, cur in zip(da.row.iloc[:-1], da.row.iloc[1:]):
                self_sims.append(cosine_similarity(X[prev], X[cur])[0, 0])
        for c, dc in d.groupby("cycle"):
            for i, j in itertools.combinations(dc.row, 2):
                cross_sims.append(cosine_similarity(X[i], X[j])[0, 0])
        opp = d[d.opposing]
        rows.append(dict(
            participant_no=p, task_type=task, condition=d.condition.iloc[0],
            self_repetition=float(np.mean(self_sims)), cross_similarity=float(np.mean(cross_sims)),
            peer_reference=float(d.text.str.contains(PEER).mean()),
            agree_opener=float(d.text.str.contains(AGREE).mean()),
            agree_opener_opposing=float(opp.text.str.contains(AGREE).mean()) if len(opp) else np.nan,
        ))
    f = pd.DataFrame(rows)
    f.to_csv(HERE / "data" / "agent_features.csv", index=False)
    pd.set_option("display.width", 200); pd.set_option("display.max_columns", 20)
    print(f.groupby(["condition", "task_type"])[["self_repetition", "cross_similarity", "peer_reference", "agree_opener", "agree_opener_opposing"]].mean().round(3))


if __name__ == "__main__":
    main()

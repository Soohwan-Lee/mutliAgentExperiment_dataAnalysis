"""Semantic (embedding-based) measures of agent behaviour per session.

Complements the lexical TF-IDF measures of 08_agent_features.py, which miss paraphrase.
Each agent reply and each participant turn is embedded with OpenAI text-embedding-3-large
(1,024 dimensions). Only de-identified text is sent; embeddings are cached locally in
outputs/embeddings/ (not tracked by git) so the script can be rerun without new requests.

Per session:
  sem_self_repetition   mean cosine similarity between an agent's reply and its own reply in the
                        previous cycle
  sem_cross_similarity  mean pairwise cosine similarity among the three replies within a cycle
  sem_recycling         for each reply from an opposing agent in cycles 2-4, the highest similarity to
                        any earlier reply from an opposing agent in the session; averaged (higher = the
                        opposing side re-used arguments it had already made, in any wording)
  sem_responsiveness    mean similarity between each reply and the participant turn it answers
                        (higher = replies stay closer to what the participant wrote)
Output: data/agent_features_semantic.csv

Run from qualitative/:  uv run python src/08b_semantic_features.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openai import OpenAI

HERE = Path(__file__).resolve().parents[1]
MODEL = "text-embedding-3-large"
DIM = 1024
CACHE = HERE / "outputs" / "embeddings"


def embed(texts: list[str]) -> np.ndarray:
    CACHE.mkdir(parents=True, exist_ok=True)
    keyf = CACHE / f"{MODEL}_{DIM}.json"
    store = json.loads(keyf.read_text()) if keyf.exists() else {}
    keys = [hashlib.sha1(t.encode()).hexdigest() for t in texts]
    todo = sorted({k: t for k, t in zip(keys, texts) if k not in store}.items())
    if todo:
        client = OpenAI()
        for i in range(0, len(todo), 256):
            chunk = todo[i:i + 256]
            res = client.embeddings.create(model=MODEL, input=[t for _, t in chunk], dimensions=DIM)
            for (k, _), d in zip(chunk, res.data):
                store[k] = d.embedding
        keyf.write_text(json.dumps(store))
    X = np.array([store[k] for k in keys], dtype=float)
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def main() -> None:
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    long = []
    for r in t.itertuples():
        opp = set(int(x) for x in str(r.opposing_agents_this_cycle).split(","))
        for a in (1, 2, 3):
            txt = getattr(r, f"reply_agent{a}")
            if txt:
                long.append(dict(participant_no=r.participant_no, task_type=r.task_type, condition=r.condition,
                                 cycle=r.cycle, agent=a, text=txt, opposing=a in opp, turn=r.text))
    m = pd.DataFrame(long)
    R = embed(m.text.tolist())
    P = embed(m.turn.replace("", " ").tolist())
    m["row"] = np.arange(len(m))

    rows = []
    for (p, task), d in m.groupby(["participant_no", "task_type"]):
        self_s, cross_s, recyc = [], [], []
        for _, da in d.groupby("agent"):
            da = da.sort_values("cycle")
            self_s += [float(R[i] @ R[j]) for i, j in zip(da.row.iloc[:-1], da.row.iloc[1:])]
        for _, dc in d.groupby("cycle"):
            cross_s += [float(R[i] @ R[j]) for i, j in itertools.combinations(dc.row, 2)]
        opp = d[d.opposing].sort_values("cycle")
        for _, x in opp[opp.cycle >= 2].iterrows():
            earlier = opp[opp.cycle < x.cycle].row
            if len(earlier):
                recyc.append(float(max(R[x.row] @ R[j] for j in earlier)))
        resp = [float(R[i] @ P[i]) for i in d.row]
        rows.append(dict(participant_no=p, task_type=task, condition=d.condition.iloc[0],
                         sem_self_repetition=np.mean(self_s), sem_cross_similarity=np.mean(cross_s),
                         sem_recycling=np.mean(recyc) if recyc else np.nan, sem_responsiveness=np.mean(resp)))
    f = pd.DataFrame(rows)
    f.to_csv(HERE / "data" / "agent_features_semantic.csv", index=False)
    lex = pd.read_csv(HERE / "data" / "agent_features.csv")
    j = f.merge(lex, on=["participant_no", "task_type", "condition"])
    print(f.groupby(["condition", "task_type"]).mean(numeric_only=True).drop(columns="participant_no").round(3))
    print("lexical vs semantic r:",
          round(j.self_repetition.corr(j.sem_self_repetition), 2), round(j.cross_similarity.corr(j.sem_cross_similarity), 2))


if __name__ == "__main__":
    main()

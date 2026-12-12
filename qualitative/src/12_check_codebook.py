"""Check that every quoted example in the codebooks occurs verbatim in the data, and in the dev split.

Quoted examples are the '...' strings in each code's `include` field and the `examples` list.
Only case and whitespace are normalised; an ellipsis (...) may stand for omitted text.
Run from qualitative/:  uv run python src/12_check_codebook.py
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", s.replace("’", "'").replace('"', "'")).strip().lower()


def main() -> int:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    split = {(p, t): x for p, t, x in zip(s.participant_no, s.task_type, s.split)}
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    r = pd.read_csv(HERE / "data" / "reflections.csv").fillna("")
    r["text"] = r[["q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]].agg(" ".join, axis=1)
    bad = 0
    for cb, df in [("turns", t), ("reflections", r)]:
        book = json.loads((HERE / "codebook" / f"codebook_{cb}.json").read_text())
        units = [(norm(x), split[(p, tt)]) for x, p, tt in zip(df.text, df.participant_no, df.task_type)]
        for c in book["codes"]:
            quotes = re.findall(r"'(.+?)'(?=;|\.?\s*$|\s+(?:after|used|because|\())", c["include"])
            quotes += [e for e in c.get("examples", []) if isinstance(e, str)]
            for q in quotes:
                parts = [p for p in norm(q).split("...") if p.strip()]
                hits = [sp for x, sp in units if all(p.strip() in x for p in parts)]
                if not hits:
                    print(f"NOT IN DATA  {cb}:{c['id']}: {q[:70]}"); bad += 1
                elif "dev" not in hits:
                    print(f"NOT IN DEV   {cb}:{c['id']}: {q[:70]}"); bad += 1
        print(f"{cb} v{book['version']}: checked")
    print(f"{bad} problems")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

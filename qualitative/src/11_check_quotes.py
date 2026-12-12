"""Check that every quotation in the manuscript appears verbatim in the de-identified data.

Parses \\pq{quote}{UNIT_ID} from the paper's .tex files and looks the quote up in the unit's text
(chat turn: the message; reflection: Q1-Q5 joined). Whitespace and LaTeX quote/escape markup are
normalised; spelling is not. Exits non-zero if any quote is missing or a redacted passage is quoted.

Usage (from qualitative/): uv run python src/11_check_quotes.py ../../IJHCI---3-Trajectories/sections
"""
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def norm(s: str) -> str:
    s = s.replace("\\%", "%").replace("\\&", "&").replace("\\_", "_").replace("``", '"').replace("''", '"')
    s = s.replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"').replace("--", "-")
    s = re.sub(r"\\textasciitilde\{\}", "~", s)
    return re.sub(r"\s+", " ", s).strip().lower()


def main() -> int:
    sec = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "IJHCI---3-Trajectories" / "sections"
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    r = pd.read_csv(HERE / "data" / "reflections.csv").fillna("")
    texts = dict(zip(t.unit_id, t.text))
    texts.update(dict(zip(r.unit_id, r[["q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]].agg(" ".join, axis=1))))
    val = pd.read_csv(HERE / "data/sessions.csv").query("split == 'val'")
    blocked = set(pd.concat([t, r]).merge(val[["participant_no", "task_type"]],
                                         on=["participant_no", "task_type"]).unit_id)
    bad = 0
    n = 0
    for f in sorted(sec.glob("*.tex")):
        src = f.read_text()
        for m in re.finditer(r"\\pq\{((?:[^{}]|\{[^{}]*\})*)\}\{([A-Z0-9]+)\}", src):
            n += 1
            q, uid = m.group(1), m.group(2)
            if uid in blocked:
                print(f"VALIDATION QUOTE in {f.name}"); bad += 1; continue
            if uid not in texts:
                print(f"MISSING UNIT {uid} in {f.name}"); bad += 1; continue
            if "[Redacted" in q or norm(q) not in norm(texts[uid]):
                print(f"NOT VERBATIM {uid} in {f.name}: {q[:80]}"); bad += 1
    print(f"{n} quotations checked, {bad} problems")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

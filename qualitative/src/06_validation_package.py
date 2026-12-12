"""Build the blind human-validation workbooks for the held-out validation split.

Creates in validation/:
  val_reflections_coding.xlsx   64 reflection units (sheet 'coding') + codebook sheet
  val_turns_coding.xlsx         256 chat turns of the same 64 sessions + codebook sheet
  recode_reflections.xlsx       13 units (20%) for intra-coder re-coding, >= 14 days later
  recode_turns.xlsx             52 turns (20%) for intra-coder re-coding, >= 14 days later
No LLM output is written to these files. Row order is shuffled (fixed seed) so that units
from the same condition or trajectory are not grouped.

Run from qualitative/:  uv run python src/06_validation_package.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "validation"
SEED = 7


def codebook_sheet(wb: Workbook, cb: dict) -> None:
    ws = wb.create_sheet("codebook")
    ws.append(["Code", "Label", "Definition", "Include", "Exclude", "Examples"])
    for c in cb["codes"]:
        ws.append([c["id"], c["label"], c["definition"], c["include"], c["exclude"], " | ".join(c["examples"])])
    ws.append([])
    ws.append(["Rules"] + cb["rules"])
    for col, w in zip("ABCDEF", [16, 28, 60, 60, 50, 60]):
        ws.column_dimensions[col].width = w
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
    for cell in ws[1]:
        cell.font = Font(bold=True)


def write_book(df: pd.DataFrame, text_cols: list[str], codes: list[str], cb: dict, path: Path, title: str) -> None:
    wb = Workbook()
    ws = wb.active
    ws.title = "coding"
    header = ["unit_id"] + text_cols + codes + ["notes"]
    ws.append(header)
    for _, r in df.iterrows():
        ws.append([r.unit_id] + [r[c] for c in text_cols] + [None] * len(codes) + [None])
    n = len(df) + 1
    dv = DataValidation(type="list", formula1='"0,1"', allow_blank=True)
    ws.add_data_validation(dv)
    first_code_col = 2 + len(text_cols)
    for j in range(first_code_col, first_code_col + len(codes)):
        col = get_column_letter(j)
        dv.add(f"{col}2:{col}{n}")
        ws.column_dimensions[col].width = 6
    fill = PatternFill("solid", fgColor="FFF4D6")
    for j, h in enumerate(header, start=1):
        c = ws.cell(row=1, column=j)
        c.font = Font(bold=True)
        c.alignment = Alignment(text_rotation=90 if h in codes else 0, vertical="bottom", wrap_text=h not in codes)
        if h in codes:
            c.fill = fill
    ws.column_dimensions["A"].width = 10
    for j, h in enumerate(text_cols, start=2):
        ws.column_dimensions[get_column_letter(j)].width = 48 if "agent" in h or h.startswith("q_") or h == "text" else 30
    for row in ws.iter_rows(min_row=2, max_col=1 + len(text_cols)):
        for cell in row:
            cell.alignment = Alignment(wrap_text=True, vertical="top")
    ws.freeze_panes = ws.cell(row=2, column=first_code_col)
    codebook_sheet(wb, cb)
    info = wb.create_sheet("how_to", 0)
    for line in [
        title,
        "",
        "Enter 1 in a code column if the code applies to the unit; leave it empty (or 0) otherwise.",
        "Apply every code that fits. Use the 'codebook' sheet. Code only the participant's text; context columns are for reading only.",
        "Do not open any file under outputs/ (LLM codings) before you have finished this workbook.",
        "Write anything unusual in 'notes'. Do not change unit_id or the row order.",
    ]:
        info.append([line])
    info.column_dimensions["A"].width = 120
    wb.save(path)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    val = s[s.split == "val"][["participant_no", "task_type"]]

    cbr = json.loads((HERE / "codebook" / "codebook_reflections.json").read_text())
    r = pd.read_csv(HERE / "data" / "reflections.csv").fillna("").merge(val, on=["participant_no", "task_type"])
    pattern_q = {
        "Majority": "Q4: When all the AIs expressed different opinions...",
        "Minority": "Q4: When one AI consistently expressed a different opinion...",
        "Diffusion": "Q4: When other AIs started to align with an initially minority opinion...",
    }
    r["statement"] = r.topic
    r["q4_prompt"] = r.condition.map(pattern_q)
    r = r.iloc[rng.permutation(len(r))].reset_index(drop=True)
    rcols = ["statement", "q_basis", "q_change", "q_publicprivate", "q4_prompt", "q_pattern", "q_other"]
    rcodes = [c["id"] for c in cbr["codes"]]
    write_book(r, rcols, rcodes, cbr, OUT / "val_reflections_coding.xlsx", f"Reflections codebook v{cbr['version']}: validation split ({len(r)} units)")

    cbt = json.loads((HERE / "codebook" / "codebook_turns.json").read_text())
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("").merge(val, on=["participant_no", "task_type"])
    t = t.sort_values(["participant_no", "task_type", "cycle"])
    t["own_earlier"] = [
        " || ".join(t[(t.participant_no == p) & (t.task_type == k) & (t.cycle < c)].text)
        for p, k, c in zip(t.participant_no, t.task_type, t.cycle)
    ]
    t["statement"] = t.topic
    # Keep the four turns of a session together (context builds up), but shuffle sessions.
    keys = t[["participant_no", "task_type"]].drop_duplicates().iloc[rng.permutation(len(val))]
    t = keys.merge(t, on=["participant_no", "task_type"], how="left")
    tcols = ["statement", "cycle", "own_earlier", "prev_agent1", "prev_agent2", "prev_agent3", "text"]
    tcodes = [c["id"] for c in cbt["codes"]]
    write_book(t, tcols, tcodes, cbt, OUT / "val_turns_coding.xlsx", f"Chat-moves codebook v{cbt['version']}: validation split ({len(t)} turns)")

    # Intra-coder re-coding subsets (20%), sampled from the same units, reshuffled.
    rr = r.sample(frac=0.2, random_state=SEED).sample(frac=1, random_state=SEED + 1)
    write_book(rr, rcols, rcodes, cbr, OUT / "recode_reflections.xlsx", "RE-CODING (intra-coder check). Do this at least 14 days after the first pass, without looking at your first pass.")
    tt = t.sample(frac=0.2, random_state=SEED).sample(frac=1, random_state=SEED + 1)
    write_book(tt, tcols, tcodes, cbt, OUT / "recode_turns.xlsx", "RE-CODING (intra-coder check). Do this at least 14 days after the first pass, without looking at your first pass.")
    print(f"reflections {len(r)}, turns {len(t)}, recode {len(rr)}/{len(tt)} -> {OUT}")


if __name__ == "__main__":
    main()

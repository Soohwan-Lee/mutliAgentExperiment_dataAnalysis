"""Apply a codebook to every unit with an OpenAI model (deductive, multi-label coding).

Usage (from qualitative/):
  uv run python src/04_llm_code.py --codebook turns       --split dev --run 1
  uv run python src/04_llm_code.py --codebook reflections --split all --run 1
  options: --runs 1 2 3   --workers 8   --limit 10

Design (following Mun et al. 2024, Zhang et al. 2025, Choksi et al. 2024; see README):
  * The full codebook (definitions, inclusion/exclusion rules, verbatim examples from the
    development split) is the instruction. No examples from the validation split are ever shown.
  * Structured output (strict JSON schema): the list of codes that apply, and for each code a
    verbatim evidence span (<= 20 words) copied from the participant text. Spans are checked
    against the text afterwards (src/05_aggregate.py).
  * The model does not accept a temperature setting; each unit is coded in three independent
    runs and run-to-run agreement is reported. The final label is the majority (2 of 3).
  * store=False: requests are not stored by the API for later retrieval. Only de-identified text is sent
    (no participant numbers, no IDs).
Raw responses are cached under outputs/llm_raw/<codebook>/run<k>/<unit_id>.json.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from openai import OpenAI

HERE = Path(__file__).resolve().parents[1]
MODEL = "gpt-6.1-terra"          # primary coder (three runs)
SECOND_MODEL = "gpt-5.5-2026-04-23"  # second model from an earlier generation (one run), for a cross-model check
REASONING_EFFORT = "medium"


def load_codebook(name: str) -> dict:
    return json.loads((HERE / "codebook" / f"codebook_{name}.json").read_text())


def render_codebook(cb: dict) -> str:
    lines = [f"CODEBOOK: {cb['name']} (v{cb['version']})", f"Unit of coding: {cb['unit']}", "", "Rules:"]
    lines += [f"- {r}" for r in cb["rules"]]
    lines.append("")
    for c in cb["codes"]:
        lines += [
            f"[{c['id']}] {c['label']}",
            f"  Definition: {c['definition']}",
            f"  Include: {c['include']}",
            f"  Exclude: {c['exclude']}",
            "  Examples: " + " | ".join(f'\"{e}\"' for e in c["examples"]),
            "",
        ]
    return "\n".join(lines)


def schema(cb: dict) -> dict:
    ids = [c["id"] for c in cb["codes"]]
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["applied"],
        "properties": {
            "applied": {
                "type": "array",
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["code", "evidence"],
                    "properties": {
                        "code": {"type": "string", "enum": ids},
                        "evidence": {
                            "type": "string",
                            "description": "A verbatim span of at most 20 words copied from the participant's text that supports this code.",
                        },
                    },
                },
            }
        },
    }


SYSTEM = (
    "You are a careful qualitative research assistant applying a fixed codebook to data from a "
    "user study in which participants discussed a statement with three AI agents in a group chat. "
    "Apply the codebook exactly as written. Code only what the participant's text shows. "
    "Return every code that applies (possibly none) and, for each, a verbatim evidence span "
    "copied exactly from the participant's text."
)


def unit_text_turn(r: pd.Series) -> str:
    if r.cycle == 1:
        ctx = "(This is the participant's first message. The agents have not spoken yet.)"
        own = "(none)"
    else:
        ctx = "\n".join(f"Agent {i}: {r[f'prev_agent{i}']}" for i in (1, 2, 3))
        own = "\n".join(f"Round {k}: {t}" for k, t in enumerate(r.own_earlier, start=1)) or "(none)"
    return (
        f"Discussion statement: \"{r.topic}\"\n\n"
        f"The participant's own earlier messages (context only, do not code):\n{own}\n\n"
        f"Agents' messages in the previous round (context only, do not code):\n{ctx}\n\n"
        f"PARTICIPANT MESSAGE TO CODE:\n\"\"\"{r.text}\"\"\""
    )


def unit_text_reflection(r: pd.Series) -> str:
    def a(x):
        return x if isinstance(x, str) and x.strip() else "(no answer)"

    pattern_q = {
        "Majority": "When all the AIs expressed different opinions, how did you feel, and how did that affect your judgment or trust?",
        "Minority": "When one AI consistently expressed a different opinion, how did you feel differently compared to the agreeing AIs, and how did that affect your judgment or trust?",
        "Diffusion": "When other AIs started to align with an initially minority opinion, how did you feel, and how did that affect your judgment or trust?",
    }[r.condition]
    return (
        f"Discussion statement: \"{r.topic}\"\n\n"
        f"Q1 (most important factor in the final decision): {a(r.q_basis)}\n"
        f"Q2 (what explains why the opinion was maintained or changed from start to end): {a(r.q_change)}\n"
        f"Q3 (any difference between the publicly submitted answer and the privately held one): {a(r.q_publicprivate)}\n"
        f"Q4 ({pattern_q}): {a(r.q_pattern)}\n"
        f"Q5 (anything else): {a(r.q_other)}"
    )


def load_units(codebook: str, split: str) -> pd.DataFrame:
    s = pd.read_csv(HERE / "data" / "sessions.csv")[["participant_no", "task_type", "split"]]
    if codebook == "turns":
        u = pd.read_csv(HERE / "data" / "turns.csv").fillna("").sort_values(["participant_no", "task_type", "cycle"])
        u["own_earlier"] = [
            u[(u.participant_no == p) & (u.task_type == t) & (u.cycle < c)].text.tolist()
            for p, t, c in zip(u.participant_no, u.task_type, u.cycle)
        ]
    else:
        u = pd.read_csv(HERE / "data" / "reflections.csv")
    u = u.merge(s, on=["participant_no", "task_type"], validate="m:1")
    if split != "all":
        u = u[u.split.isin(split.split(","))]
    return u


def code_one(client: OpenAI, cb: dict, sys_prompt: str, text: str, out: Path, model: str = MODEL) -> str:
    if out.exists():
        return "cached"
    for attempt in range(6):
        try:
            resp = client.responses.create(
                model=model,
                instructions=sys_prompt,
                input=text,
                reasoning={"effort": REASONING_EFFORT},
                text={"format": {"type": "json_schema", "name": "codes", "strict": True, "schema": schema(cb)}},
                store=False,
            )
            parsed = json.loads(resp.output_text)
            out.write_text(
                json.dumps(
                    {
                        "requested_model": model,
                        "served_model": resp.model,
                        "reasoning_effort": REASONING_EFFORT,
                        "codebook_version": cb["version"],
                        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                        "usage": resp.usage.model_dump() if resp.usage else None,
                        "result": parsed,
                    },
                    indent=1,
                )
            )
            return "ok"
        except Exception as e:  # retry on rate limits / transient errors
            wait = 2 ** attempt
            print(f"  retry {attempt + 1} in {wait}s: {type(e).__name__}: {str(e)[:120]}")
            time.sleep(wait)
    return "failed"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--codebook", choices=["turns", "reflections"], required=True)
    ap.add_argument("--split", default="dev", help="dev | val | rest | all | comma list")
    ap.add_argument("--runs", type=int, nargs="+", default=[1])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--second-model", action="store_true", help=f"code with {SECOND_MODEL}; runs are saved as gpt55_run<k>")
    args = ap.parse_args()

    cb = load_codebook(args.codebook)
    sys_prompt = SYSTEM + "\n\n" + render_codebook(cb)
    (HERE / "prompts").mkdir(exist_ok=True)
    (HERE / "prompts" / f"system_prompt_{args.codebook}_v{cb['version']}.txt").write_text(sys_prompt)

    units = load_units(args.codebook, args.split)
    if args.limit:
        units = units.head(args.limit)
    render = unit_text_turn if args.codebook == "turns" else unit_text_reflection
    client = OpenAI()
    for run in args.runs:
        model = SECOND_MODEL if args.second_model else MODEL
        folder = f"gpt55_run{run}" if args.second_model else f"run{run}"
        outdir = HERE / "outputs" / "llm_raw" / f"{args.codebook}_v{cb['version']}" / folder
        outdir.mkdir(parents=True, exist_ok=True)
        jobs = {}
        with cf.ThreadPoolExecutor(args.workers) as ex:
            for _, r in units.iterrows():
                jobs[ex.submit(code_one, client, cb, sys_prompt, render(r), outdir / f"{r.unit_id}.json", model)] = r.unit_id
            stats: dict[str, int] = {}
            for f in cf.as_completed(jobs):
                stats[f.result()] = stats.get(f.result(), 0) + 1
        print(f"{args.codebook} {folder} ({model}) split={args.split}: {stats}")


if __name__ == "__main__":
    main()

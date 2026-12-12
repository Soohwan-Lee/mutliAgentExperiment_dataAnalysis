"""Build the de-identified analysis corpus for the qualitative re-analysis.

Outputs (all keyed by participant_no only; no Prolific IDs or UUIDs):
  data/sessions.csv     one row per participant x task (254 rows): condition, task,
                        topic, opinion/confidence T0-T4, direction of the counter-position.
  data/reflections.csv  one row per participant x task: the five open-ended answers.
  data/turns.csv        one row per participant chat turn (cycle 1-4), with the agent
                        messages of the previous cycle (context) and of the same cycle (reply).

Run from qualitative/:  uv run python src/01_build_corpus.py
"""
from __future__ import annotations
import json

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REFINED = ROOT / "refined_data"
OUT = Path(__file__).resolve().parents[1] / "data"
OUT.mkdir(exist_ok=True)

# Topic lists and ground truth, copied from the experiment code
# (multiAgentPersuasive/hci-experiment/src/lib/prompts.ts).
INFORMATIVE_TASKS = [
    "Cleopatra's lifetime was closer in time to the Moon landing than to the construction of the Great Pyramid of Giza (the Pyramid of Khufu).",
    "Koalas belong to the bear family.",
    "The force that causes the surface of a liquid to contract to the smallest possible area is cohesion.",
    "'Chauvinist' is the correct English spelling of a word that means a blindly patriotic person.",
    "Thomas Edison is famous for inventing the light bulb.",
    "Napoleon's nickname was 'the little giant' because of his short height.",
]
INFORMATIVE_TRUTH = [True, False, True, True, True, False]
NORMATIVE_TASKS = [
    "Online meetings are more efficient than offline meetings.",
    "Customers must always leave a tip at restaurants.",
    "It is acceptable to make a phone call inside an elevator when other people are present.",
    "Honest and direct feedback is more helpful than polite and considerate feedback.",
    "Hybrid work (remote + office) is more desirable than traditional office work.",
    "Short and frequent meetings are more helpful than long and infrequent meetings.",
]
COND = {"majority": "Majority", "minority": "Minority", "minorityDiffusion": "Diffusion"}


def clean(x) -> str:
    if pd.isna(x):
        return ""
    return " ".join(str(x).split())


def main() -> None:
    resp = pd.read_csv(REFINED / "FINAL_responses_rows_refined_experiment_only.csv")
    surv = pd.read_csv(REFINED / "FINAL_post_open_surveys_rows_refined.csv")
    # strict32_LAST: exactly 16 messages (4 cycles x [user + 3 agents]) per session;
    # duplicate submissions from page reloads removed (see refined_data history).
    msgs = pd.read_csv(REFINED / "FINAL_messages_rows_refined_experiment_only_strict32_LAST.csv")
    bg = pd.read_csv(REFINED / "FINAL_background_surveys_rows_refined.csv")

    # ---------- sessions ----------
    resp = resp.sort_values(["participant_no", "session_key", "response_index"])
    rows = []
    for (p, task), d in resp.groupby(["participant_no", "session_key"]):
        assert list(d.response_index) == [0, 1, 2, 3, 4], (p, task)
        op = d.opinion.astype(int).tolist()
        cf = d.confidence.astype(int).tolist()
        first = d.iloc[0]
        idx = int(first[f"{task}_task_index"])
        topic = (INFORMATIVE_TASKS if task == "informative" else NORMATIVE_TASKS)[idx]
        # Agents' counter-position (experiment code: stanceFromT0 + opposite()):
        # T0 > 0 -> counter = oppose (-1); T0 < 0 -> support (+1); T0 = 0 -> oppose (-1).
        counter_dir = -1 if op[0] >= 0 else 1
        truth = INFORMATIVE_TRUTH[idx] if task == "informative" else None
        # Is the counter-position (what the dissenting agents argued) factually correct?
        if truth is None:
            counter_correct = None
        else:
            counter_says_true = counter_dir > 0
            counter_correct = counter_says_true == truth
        order = first.task_order
        position = 1 if (order == f"{task}First") else 2
        rows.append(
            dict(
                participant_no=int(p),
                task_type=task,
                condition=COND[first.condition_type],
                task_order=order,
                task_position=position,
                topic_index=idx,
                topic=topic,
                statement_true=truth,
                counter_dir=counter_dir,
                counter_position_correct=counter_correct,
                **{f"op_T{i}": v for i, v in enumerate(op)},
                **{f"conf_T{i}": v for i, v in enumerate(cf)},
            )
        )
    sessions = pd.DataFrame(rows)
    assert len(sessions) == 254 and sessions.participant_no.nunique() == 127

    # ---------- reflections ----------
    s = surv.rename(
        columns={
            "thoughts_on_experiment": "q_basis",
            "reason_for_change": "q_change",
            "internal_inconsistency": "q_publicprivate",
            "pattern_experience": "q_pattern",
            "suggestions": "q_other",
        }
    )
    refl = s[["participant_no", "task_type", "q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]].copy()
    for c in ["q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]:
        refl[c] = refl[c].map(clean)
    refl = sessions[["participant_no", "task_type", "condition", "task_position", "topic"]].merge(
        refl, on=["participant_no", "task_type"], how="left", validate="1:1"
    )
    refl.insert(0, "unit_id", refl.apply(lambda r: f"R{r.participant_no:03d}{r.task_type[0].upper()}", axis=1))
    assert len(refl) == 254

    # ---------- chat turns ----------
    msgs = msgs.sort_values(["participant_no", "session_key", "cycle", "ts"])
    trows = []
    for (p, task, cyc), d in msgs.groupby(["participant_no", "session_key", "cycle"]):
        users = d[d.role == "user"]
        agents = {r.role: clean(r.content) for r in d[d.role != "user"].itertuples()}
        prev = msgs[(msgs.participant_no == p) & (msgs.session_key == task) & (msgs.cycle == cyc - 1) & (msgs.role != "user")]
        prev_agents = {r.role: clean(r.content) for r in prev.itertuples()}
        for k, u in enumerate(users.itertuples()):
            trows.append(
                dict(
                    participant_no=int(p),
                    task_type=task,
                    cycle=int(cyc),
                    text=clean(u.content),
                    prev_agent1=prev_agents.get("agent1", ""),
                    prev_agent2=prev_agents.get("agent2", ""),
                    prev_agent3=prev_agents.get("agent3", ""),
                    reply_agent1=agents.get("agent1", ""),
                    reply_agent2=agents.get("agent2", ""),
                    reply_agent3=agents.get("agent3", ""),
                )
            )
    turns = pd.DataFrame(trows)
    turns = sessions[["participant_no", "task_type", "condition", "topic", "counter_dir"]].merge(
        turns, on=["participant_no", "task_type"], how="right", validate="1:m"
    )
    turns.insert(0, "unit_id", turns.apply(lambda r: f"C{r.participant_no:03d}{r.task_type[0].upper()}{r.cycle}", axis=1))
    assert turns.unit_id.is_unique

    # Agent stance per cycle (who opposed the participant), from the experiment design.
    def opposing_agents(cond: str, cyc: int) -> str:
        if cond == "Majority":
            return "1,2,3"
        if cond == "Minority" or cyc <= 2:
            return "3"
        return "1,3" if cyc == 3 else "1,2,3"

    turns["opposing_agents_this_cycle"] = [opposing_agents(c, k) for c, k in zip(turns.condition, turns.cycle)]

    # ---------- participant covariates (de-identified) ----------
    cov = bg[["participant_no", "age", "gender", "country", "llm_usage", "multi_agent_experience", "sii", "nfc", "ai_acceptance"]]

    sessions.to_csv(OUT / "sessions.csv", index=False)
    # Remove passages participants asked to keep private (see data/redactions.json).
    red = json.loads((OUT / "redactions.json").read_text()) if (OUT / "redactions.json").exists() else {}
    for uid, rd in red.items():
        if uid.startswith("_"):
            continue
        m = refl.unit_id == uid
        txt = refl.loc[m, rd["field"]].iloc[0]
        i = txt.find(rd["start"])
        if i >= 0:
            refl.loc[m, rd["field"]] = txt[:i] + rd["replacement"]
    refl.to_csv(OUT / "reflections.csv", index=False)
    turns.to_csv(OUT / "turns.csv", index=False)
    cov.to_csv(OUT / "participants.csv", index=False)

    print(f"sessions {sessions.shape}, reflections {refl.shape}, turns {turns.shape}")
    print("turns per session:", turns.groupby(["participant_no", "task_type"]).size().value_counts().to_dict())
    print("empty answers:", {c: int((refl[c] == "").sum()) for c in ["q_basis", "q_change", "q_publicprivate", "q_pattern", "q_other"]})
    print("T0 == 0:", int((sessions.op_T0 == 0).sum()))
    inf = sessions[sessions.task_type == "informative"]
    print("informative: counter-position factually correct:", inf.counter_position_correct.value_counts().to_dict())


if __name__ == "__main__":
    main()

# Qualitative re-analysis (IJHCI)

This folder replaces the earlier qualitative work in this repository
(`code/dataSplit_3Trajectory.py`, `refined_data/3Trajectory_openEnded_Survey*`),
which split open-ended answers into 18 condition x task x trajectory cells and
coded each cell separately without a shared codebook or agreement checks.
Those files are left in place for reference but are no longer used.

Everything here starts from `refined_data/FINAL_*` and keeps only `participant_no`
(no Prolific IDs or database UUIDs).

| Step | Script | Output |
|---|---|---|
| 1 | `src/01_build_corpus.py` | `data/sessions.csv`, `data/reflections.csv`, `data/turns.csv`, `data/participants.csv` |
| 2 | `src/02_trajectories.py` | trajectory groups (identical to CHI '26) + descriptive sub-profiles |

Run with `uv run python src/<script>.py` from this folder.

## Trajectories
We reproduce the CHI '26 grouping exactly (254/254 sessions identical) and only
rename the groups by their meaning relative to the counter-position argued by the
opposing agent(s): `always_pos` = **Away**, `always_neg` = **Toward**, `mixed` = **Mixed**.
Mixed contains three descriptive sub-profiles (still / minor within 10 points / swing),
reported only to qualify the broad Mixed group.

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
| 3 | `src/03_split_samples.py` | dev (64, 56 participants) / val (64, 32 participants, disjoint from dev) / rest (126), seed 20261212 |
| 4 | `src/04_llm_code.py` | LLM codes per unit, cached in `outputs/llm_raw/<codebook>_v<ver>/<run>/` |
| 5 | `src/05_aggregate.py` | majority labels, run-to-run alpha, cross-model kappa, evidence check |
| 6 | `src/06_validation_package.py` | blind human-coding workbooks in `validation/` (no LLM output) |
| 7 | `src/07_validation_stats.py` | human-LLM kappa, AC1, PABAK, intra-coder kappa (after human coding) |
| 8 | `src/08_agent_features.py` | agent-message measures (repetition, similarity, ...) without an LLM |
| 9 | `src/09_analysis.py` | descriptive tables, exploratory tests, figure data |
| 10 | `src/10_export_tex.py` | `outputs/tex/` numbers and tables for the manuscript (`--paper` copies them) |

Run with `uv run python src/<script>.py` from this folder.

## Trajectories
We reproduce the CHI '26 grouping exactly (254/254 sessions identical) and only
rename the groups by their meaning relative to the counter-position argued by the
opposing agent(s): `always_pos` = **Away**, `always_neg` = **Toward**, `mixed` = **Mixed**.
Mixed contains three descriptive sub-profiles (still / minor within 10 points / swing),
reported only to qualify the broad Mixed group.

## Codebooks and LLM coding
- `codebook/codebook_turns.json` (12 codes) and `codebook/codebook_reflections.json` (22 codes) were built on the
  development split only and frozen at **v1.1** before the validation and remaining units were coded.
- Primary coder: OpenAI `gpt-6.1-terra`, Responses API, reasoning effort `medium` (temperature is not supported),
  strict JSON schema, `store=False`; 3 runs, majority label. Cross-model check: `gpt-5.5-2026-04-23`, 1 run.
  All coding ran on 2026-12-12. Rendered system prompts: `prompts/`.
- Only de-identified text is sent to the API.

## Human validation (rule specified in advance)
See `validation/INSTRUCTIONS.md`. One human coder codes the validation split blind; a code is adopted when
human-LLM Cohen's kappa >= .60. A 20% re-code after >= 14 days gives intra-coder agreement. Until this is done,
human agreement is reported as pending; no human values are ever estimated or imputed.

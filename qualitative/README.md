# Qualitative re-analysis

Codebook-based analysis of the 1,015 participant chat turns and 254 reflections, linked to the opinion trajectories recorded during the experiment. This folder replaces the earlier qualitative files in this repository (`code/dataSplit_3Trajectory.py`, `refined_data/3Trajectory_openEnded_Survey*`). Those files split the open-ended answers into 18 cells and coded each cell separately, without a shared codebook or agreement checks.

## Quick start

```bash
uv sync                                        # Python >= 3.11
uv run python src/09_analysis.py               # descriptive tables and tests   -> outputs/analysis/
uv run python src/13_process_analysis.py       # turn-level, switch, semantic   -> outputs/analysis/process_*
uv run python src/14_contrasts.py              # exploratory timing, accounts and factual endpoints
uv run python src/15_person_situation.py       # cross-task consistency within participants
uv run python src/10_export_tex.py [--paper ../../<manuscript repo>]   # numbers and tables -> outputs/tex/
```

All LLM outputs and embeddings are cached, so these steps need no API key. Scripts 04 and 08b call the OpenAI API and need `OPENAI_API_KEY`.

## Pipeline

| Step | Script | What it does | Main output |
|---|---|---|---|
| 1 | `01_build_corpus.py` | De-identified corpus from `refined_data/FINAL_*`, keyed by `participant_no` only | `data/sessions.csv`, `turns.csv`, `reflections.csv`, `participants.csv` |
| 2 | `02_trajectories.py` | Opinion trajectories, identical to CHI '26 (254/254 sessions) | columns in `data/sessions.csv` |
| 3 | `03_split_samples.py` | dev 64 / val 64 / rest 126 sessions; val is participant-disjoint from dev (seed 20261212) | `split` column |
| 4 | `04_llm_code.py` | LLM coding of every unit | `outputs/llm_raw/<codebook>_v<ver>/<run>/` |
| 5 | `05_aggregate.py` | Majority labels, run-to-run Krippendorff α, cross-model κ, evidence-span check | `outputs/labels_*.csv`, `reliability_runs_*.csv` |
| 6 | `06_validation_package.py` | Blind human-coding workbooks (no model output) | `validation/*.xlsx` |
| 6b | `06b_coding_app.py` | Offline single-file coding apps; `--audit` builds the post-hoc audit of sparse codes | `validation/coding_app/*.html` |
| 7 | `07_validation_stats.py` | Human–LLM κ (95% CI), PABAK, Gwet's AC1, intra-coder κ, second-coder κ | `outputs/validation_*.csv` |
| 8 | `08_agent_features.py` | Word-based agent measures: TF-IDF self-repetition and cross-agent similarity, peer reference, agreement openers | `data/agent_features.csv` |
| 8b | `08b_semantic_features.py` | Meaning-based agent measures with `text-embedding-3-large`: self-repetition, cross-agent similarity, argument recycling, responsiveness | `data/agent_features_semantic.csv` |
| 9 | `09_analysis.py` | Prevalence by task, condition, cycle and trajectory; CMH/Fisher tests with BH correction; say–do; correct vs. incorrect counter-position; sensitivity checks | `outputs/analysis/`, `outputs/figure_data/` |
| 10 | `10_export_tex.py` | Every number and table used in the manuscript, as `\val{key}` macros | `outputs/tex/` |
| 11 | `11_check_quotes.py` | Checks that every quotation in the manuscript occurs verbatim under its unit label | console |
| 12 | `12_check_codebook.py` | Checks that every codebook example occurs verbatim in the dev split | console |
| 13 | `13_process_analysis.py` | GEE of the opinion updates before and after each move; Diffusion vs. Minority cycle updates; semantic measures vs. appraisals; GEE robustness of the Toward/Away contrasts with participant clusters | `outputs/analysis/process_*`, `outputs/figure_data/process.json` |
| 14 | `14_contrasts.py` | Paired update contrasts, threshold sensitivity, final polarity and ASK by correctness interaction | `outputs/analysis/contrasts.json` |
| 15 | `15_person_situation.py` | Which outcomes recur within a person across the two tasks: trajectory agreement, net-movement correlation, condition-stratified Mantel–Haenszel tests per code (BH), agent-adjusted GEE for recurring appraisals, task-order check | `outputs/analysis/person_*` |

## Trajectories

The CHI '26 grouping is reproduced exactly. The groups are renamed by their meaning relative to the counter-position argued by the opposing agents: `always_pos` → **Away**, `always_neg` → **Toward**, `mixed` → **Mixed**. Three descriptive sub-profiles of Mixed (still / minor ≤ 10 points / swing) are reported only to qualify the group.

## Codebooks and LLM coding

- **Codebooks** (`codebook/*.json`, v1.2):
  - Turns: 12 codes plus a regex indicator for addressing an agent by name.
  - Reflections: 22 codes in three groups (basis of judgment, appraisal of the agents, outcome and experience).
  - Both were developed on the dev split only and frozen before the remaining units were coded.
  - v1.2 changed only the inclusion examples, which are now verbatim from the dev split (see `changelog` in each file). All units were then re-coded.
- **Coders:**
  - Primary: `gpt-6.1-terra` via the Responses API, reasoning effort `medium`, strict JSON schema with a verbatim evidence span per code, `store=False`. Three runs, majority label.
  - Cross-model check: `gpt-5.5-2026-04-23`, one run.
  - The rendered system prompts are in `prompts/`.
- **Reliability (v1.2):**
  - Run-to-run α ≥ .88 for every code.
  - Cross-model κ: median .82 for turns and .90 for reflections.
  - 99.9% of evidence spans are verbatim.
  - See `outputs/reliability_runs_*.csv`.
- **Privacy:**
  - Only de-identified text is sent to the API.
  - One reflection passage is redacted in the published corpus (`data/redactions.json`); the v1.2 coding ran on the redacted text.
  - Embeddings are cached locally in `outputs/embeddings/` and are not committed.

## Human validation

The procedure is in [`validation/INSTRUCTIONS.md`](validation/INSTRUCTIONS.md), and the decision rules were fixed in advance.

- **Blind coding.** The first author codes the 64-session validation split blind in the offline coding app. This study uses one human coder.
- **Adoption rule.** A code is adopted when human–LLM κ ≥ .60. Sparse codes (fewer than 10 positives in the validation split) are reported with AC1 and PABAK.
- **Intra-coder agreement.** A 20% re-code after ≥ 14 days gives intra-coder agreement.
- **Sparse-code audit.** After the blind pass, every LLM-positive unit for a code with fewer than 30 corpus positives is audited.
- **Until this is complete,** human agreement is reported as pending. No human values are estimated or imputed.

## Folder contents

```
data/          de-identified corpus and agent measures
codebook/      codebooks (JSON)
prompts/       rendered system prompts per codebook version
src/           pipeline scripts (above)
outputs/
  llm_raw/       raw model outputs per codebook version and run (v1.0 pilot, v1.1, v1.2)
  analysis/      analysis tables (CSV/JSON)
  figure_data/   inputs to the manuscript figures
  tex/           generated LaTeX numbers and tables
validation/    coding apps, workbooks and instructions for human validation
```

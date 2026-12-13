# Multi-Agent Social Influence Experiment — Data and Analysis

Data and analysis code for an online experiment in which **127 participants** discussed one normative (value-based) and one informational (true/false) statement with **three LLM agents**. The agents were arranged in one of three agreement structures:

| Condition | Agents arguing the counter-position |
|---|---|
| **Majority** | all three agents, throughout |
| **Minority** | one agent, throughout; the other two support the participant |
| **Diffusion** | one agent in cycles 1–2; a second agent switches in cycle 3 and the third in cycle 4 |

Each session had four chat cycles. Participants reported their opinion (−50 to +50) and confidence at baseline (T0) and after every cycle (T1–T4), and wrote a reflection afterwards. Two tasks × 127 participants gives **254 sessions**, **1,015 participant chat turns** and **254 reflections**.

## Publications using this repository

| Paper | Analysis | Code in this repository |
|---|---|---|
| Lee, S. & Lee, K. (2026). *Understanding Compliance and Conversion Dynamics in Multi-Agent Collectives.* CHI '26. [doi:10.1145/3772318.3790385](https://doi.org/10.1145/3772318.3790385) | Condition-level opinion and confidence change, perceptions of agents, opinion trajectories | [`code/`](code) (R) |
| Lee, S. & Lee, K. (2026). *Multi-Agent Consensus as a Cognitive Bias Trigger in Human-AI Interaction.* CHI '26 Bias4Trust workshop. [arXiv:2604.22277](https://arxiv.org/abs/2604.22277) | Short interpretive summary of the reflections | — |
| Qualitative companion paper (under review) | Codebook analysis of chat turns and reflections, turn-by-turn ordering of moves and opinion updates, say–do comparison, agent text measures | [`qualitative/`](qualitative) (Python, `uv`) |

## Repository layout

```
.
├── qualitative/          Qualitative re-analysis (self-contained; start here for the chat and reflection data)
│   ├── data/             De-identified corpus: sessions, chat turns, reflections, agent text measures
│   ├── codebook/         Turn and reflection codebooks (JSON, v1.2)
│   ├── prompts/          Rendered system prompts sent to the LLM coder
│   ├── src/              Pipeline scripts 01–13
│   ├── outputs/          Raw model outputs, labels, reliability, analysis tables, figure data, TeX numbers
│   └── validation/       Blind human-coding package (offline coding app + workbooks) and instructions
├── code/                 R scripts for the CHI '26 quantitative analysis and figures
├── refined_data/         Cleaned study tables used by code/ and by qualitative/src/01_build_corpus.py
└── raw_data/             Original database and recruitment-platform exports (input to code/data_preprocessing.R)
```

### Quantitative analysis (CHI '26)

The R scripts in `code/` read the `refined_data/FINAL_*` tables.

| Script | Purpose |
|---|---|
| `data_preprocessing.R` | Builds the approved-participant tables in `refined_data/` from `raw_data/` |
| `dataAnalysis_SIMA_REALFINAL.R` | Mixed models (opinion, confidence, agent perceptions) with Type-III ANOVA and contrasts |
| `dataAnalysis_SIMA_Trajectory_REALFINAL.R` | Trajectory classification (`always_pos` / `always_neg` / `mixed`) and trajectory LMMs |
| `dataVisualization_SIMA_EMMs_REALFINAL.R`, `dataVisualization_SIMA_3Trajectory_EMMs_REALFINAL.R` | Figures for the condition-level and trajectory-level results |
| `agentExploratory_SIMA.R`, `response_SIMA.R` | Exploratory agent-perception and background-survey summaries |

Scripts without the `REALFINAL` suffix are earlier working versions, kept for provenance.

### Qualitative analysis

See [`qualitative/README.md`](qualitative/README.md). In brief: chat turns and reflections were coded with two frozen codebooks by an LLM (`gpt-6.1-terra`, three runs with a majority label, plus `gpt-5.5` as a cross-model check). Every code carries a verbatim evidence span, and a participant-disjoint validation split is held out for blind human coding. Every number in the companion manuscript is produced by `qualitative/src/10_export_tex.py`.

```bash
cd qualitative
uv sync
uv run python src/09_analysis.py          # descriptive tables and tests
uv run python src/13_process_analysis.py  # turn-level, switch and semantic analyses
```

Re-running the LLM coding (`src/04_llm_code.py`) or the embeddings (`src/08b_semantic_features.py`) requires an `OPENAI_API_KEY`. The cached outputs in `qualitative/outputs/` reproduce every downstream result without it.

### Superseded files

`code/dataSplit_3Trajectory.py` and `refined_data/3Trajectory_openEnded_Survey*/` contain an earlier split of the open-ended answers into 18 condition × task × trajectory cells. They were replaced by `qualitative/` and are kept only for provenance.

## Data and privacy

- Use `qualitative/data/` for analysis of the chat and reflection text. It is keyed by `participant_no` only, and one passage that a participant asked to keep private is redacted (`qualitative/data/redactions.json`).
- Recruitment records (`raw_data/participants_rows*`, `raw_data/prolific_export_*`, `refined_data/*participants_rows*`, `refined_data/approved_prolific_ids*`) are published only as `*_deid.csv` copies: every Prolific, study and session ID is replaced by a keyed pseudonym (consistent across files, so joins still work) and completion codes are blanked. The identifiable originals are kept offline.
- Only de-identified text was sent to external APIs, with `store=False`.
- Participants consented to the use of their responses for research. Please do not attempt to re-identify participants.

## Citation

If you use this repository, please cite the CHI '26 paper:

```bibtex
@inproceedings{lee2026compliance,
  author    = {Lee, Soohwan and Lee, Kyungho},
  title     = {Understanding Compliance and Conversion Dynamics in Multi-Agent Collectives},
  booktitle = {Proceedings of the 2026 CHI Conference on Human Factors in Computing Systems},
  year      = {2026},
  doi       = {10.1145/3772318.3790385}
}
```

## Contact

Soohwan Lee, Department of Design, UNIST. Questions and issues are welcome via GitHub Issues.

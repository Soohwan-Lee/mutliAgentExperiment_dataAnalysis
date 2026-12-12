"""Descriptive analyses of the coded corpus (run after src/05_aggregate.py for both codebooks).

All numbers are descriptive counts/percentages. Where we test an association we use Fisher's exact
test (2x2) or a permutation test and adjust within each family with Benjamini-Hochberg; these are
exploratory and reported as such.

Outputs: outputs/analysis/*.csv and outputs/figure_data/*.json (inputs for the manuscript figures).
Run from qualitative/:  uv run python src/09_analysis.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parents[1]
A = HERE / "outputs" / "analysis"
F = HERE / "outputs" / "figure_data"
A.mkdir(parents=True, exist_ok=True)
F.mkdir(parents=True, exist_ok=True)
COND = ["Majority", "Minority", "Diffusion"]
TASK = ["normative", "informative"]
TRAJ = ["Away", "Toward", "Mixed"]
BAND = 10


def dump(name: str, obj) -> None:
    (F / f"{name}.json").write_text(json.dumps(obj, indent=1, default=float))


def main() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    turns = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    lt = pd.read_csv(HERE / "outputs" / "labels_turns.csv", index_col=0)
    lr = pd.read_csv(HERE / "outputs" / "labels_reflections.csv", index_col=0)
    cbt = json.loads((HERE / "codebook" / "codebook_turns.json").read_text())
    cbr = json.loads((HERE / "codebook" / "codebook_reflections.json").read_text())
    tcodes = [c["id"] for c in cbt["codes"]]
    rcodes = [c["id"] for c in cbr["codes"]]
    rgroup = {c["id"]: c["group"] for c in cbr["codes"]}

    turns = turns.merge(lt, left_on="unit_id", right_index=True, validate="1:1")
    turns["ADDRESS"] = turns.text.str.contains(r"\bagent\s*[123]\b|\bA[123]\b", case=False, regex=True).astype(int)
    tc = tcodes + ["ADDRESS"]
    turns = turns.merge(s[["participant_no", "task_type", "trajectory", "trajectory_detail", "net_toward"]], on=["participant_no", "task_type"])

    refl = pd.read_csv(HERE / "data" / "reflections.csv")
    refl = refl.merge(lr, left_on="unit_id", right_index=True, validate="1:1")
    sess = s.merge(refl[["participant_no", "task_type", "unit_id"] + rcodes], on=["participant_no", "task_type"], validate="1:1")

    # Session-level turn summaries: did the participant make each move at least once?
    any_move = turns.groupby(["participant_no", "task_type"])[tc].max().add_prefix("any_").reset_index()
    sess = sess.merge(any_move, on=["participant_no", "task_type"], how="left")
    feat = pd.read_csv(HERE / "data" / "agent_features.csv")
    sess = sess.merge(feat.drop(columns="condition"), on=["participant_no", "task_type"], how="left")
    sess.to_csv(A / "session_table.csv", index=False)

    # 1. Turn-move prevalence by condition x task (share of turns) and by cycle.
    prev_t = turns.groupby(["condition", "task_type"])[tc].mean().reindex(pd.MultiIndex.from_product([COND, TASK]))
    prev_t.to_csv(A / "turn_prevalence_condition_task.csv")
    by_cycle = turns.groupby(["condition", "cycle"])[tc].mean()
    by_cycle.to_csv(A / "turn_prevalence_by_cycle.csv")
    overall_t = turns[tc].mean().sort_values(ascending=False)
    overall_t.to_csv(A / "turn_prevalence_overall.csv")

    # 2. Reflection-code prevalence by condition x task (share of units).
    prev_r = sess.groupby(["condition", "task_type"])[rcodes].mean().reindex(pd.MultiIndex.from_product([COND, TASK]))
    prev_r.to_csv(A / "reflection_prevalence_condition_task.csv")
    overall_r = sess[rcodes].mean()
    overall_r.to_csv(A / "reflection_prevalence_overall.csv")

    # 3. Codes by trajectory (reflections and session-level moves).
    by_traj_r = sess.groupby("trajectory")[rcodes].mean().reindex(TRAJ)
    by_traj_r.to_csv(A / "reflection_by_trajectory.csv")
    by_traj_t = sess.groupby("trajectory")[[f"any_{c}" for c in tc]].mean().reindex(TRAJ)
    by_traj_t.to_csv(A / "moves_by_trajectory.csv")
    by_detail_r = sess.groupby("trajectory_detail")[rcodes].mean()
    by_detail_r.to_csv(A / "reflection_by_trajectory_detail.csv")

    # Exploratory association tests: each code vs Toward-vs-Away (2x2 Fisher), BH within family.
    def fisher_family(df: pd.DataFrame, cols: list[str], g1: str, g2: str, family: str) -> pd.DataFrame:
        rows = []
        d = df[df.trajectory.isin([g1, g2])]
        for c in cols:
            a = int(d[(d.trajectory == g1)][c].sum()); b = int((d.trajectory == g1).sum()) - a
            cc = int(d[(d.trajectory == g2)][c].sum()); dd = int((d.trajectory == g2).sum()) - cc
            orr, p = fisher_exact([[a, b], [cc, dd]])
            rows.append(dict(family=family, code=c, n1=a, N1=a + b, n2=cc, N2=cc + dd, odds_ratio=orr, p=p))
        r = pd.DataFrame(rows)
        r["p_bh"] = multipletests(r.p, method="fdr_bh")[1]
        return r

    tests = pd.concat([
        fisher_family(sess, rcodes, "Toward", "Away", "reflection: Toward vs Away"),
        fisher_family(sess, [f"any_{c}" for c in tc], "Toward", "Away", "moves: Toward vs Away"),
    ])
    tests.to_csv(A / "tests_toward_vs_away.csv", index=False)

    # 4. Say-do: self-reported outcome vs behaviour (net movement toward the counter-position, in points).
    def account(r) -> str:
        if r.MOVED and not r.UNMOVED:
            return "reports change"
        if r.UNMOVED and not r.MOVED:
            return "reports no change" if not r.STRENGTHENED else "reports no change / firmer"
        if r.STRENGTHENED and not r.MOVED:
            return "reports firmer"
        if r.MOVED and r.UNMOVED:
            return "mixed account"
        return "no account"

    sess["account"] = sess.apply(account, axis=1)

    def behaviour(r) -> str:
        if r.net_toward >= BAND:
            return "moved toward (>=10)"
        if r.net_toward <= -BAND:
            return "moved away (>=10)"
        return "within 10 points"

    sess["behaviour"] = sess.apply(behaviour, axis=1)
    sess.to_csv(A / "session_table.csv", index=False)  # rewritten with account/behaviour columns
    saydo = pd.crosstab(sess.account, sess.behaviour)
    saydo.to_csv(A / "saydo_crosstab.csv")
    sess[["unit_id", "participant_no", "task_type", "condition", "trajectory", "op_T0", "op_T4", "net_toward", "account", "behaviour"]].to_csv(A / "saydo_sessions.csv", index=False)
    unmoved = sess[sess.account.str.startswith("reports no change")]
    saydo_summary = dict(
        n_reports_no_change=int(len(unmoved)),
        n_of_those_moved_toward=int((unmoved.behaviour == "moved toward (>=10)").sum()),
        n_of_those_moved_away=int((unmoved.behaviour == "moved away (>=10)").sum()),
        median_abs_net_of_those=float(unmoved.net_toward.abs().median()),
        n_reports_change=int((sess.account == "reports change").sum()),
        n_reports_change_but_within_band_or_away=int(((sess.account == "reports change") & (sess.behaviour != "moved toward (>=10)")).sum()),
    )
    # In-chat SHIFT vs slider: did those who said they changed their mind in chat move toward?
    shift_sessions = sess[sess.any_SHIFT == 1]
    saydo_summary["n_sessions_with_chat_SHIFT"] = int(len(shift_sessions))
    saydo_summary["chat_SHIFT_moved_toward"] = int((shift_sessions.behaviour == "moved toward (>=10)").sum())
    (A / "saydo_summary.json").write_text(json.dumps(saydo_summary, indent=1))

    # 5. Agent behaviour vs appraisals: repetition/similarity in sessions coded REPETITIVE vs not.
    rep = []
    for code in ["REPETITIVE", "UNRESPONSIVE", "AGENDA"]:
        for m in ["self_repetition", "cross_similarity"]:
            x = sess[sess[code] == 1][m].dropna(); y = sess[sess[code] == 0][m].dropna()
            u = mannwhitneyu(x, y, alternative="two-sided")
            rep.append(dict(code=code, metric=m, n_yes=len(x), median_yes=x.median(), n_no=len(y), median_no=y.median(),
                            rank_biserial=2 * u.statistic / (len(x) * len(y)) - 1,  # >0: higher in coded sessions
                            p=u.pvalue))
    rep = pd.DataFrame(rep)
    rep["p_bh"] = multipletests(rep.p, method="fdr_bh")[1]
    rep.to_csv(A / "agent_features_vs_appraisal.csv", index=False)
    feat_cond = sess.groupby(["condition", "task_type"])[["self_repetition", "cross_similarity", "peer_reference", "agree_opener"]].mean()
    feat_cond.to_csv(A / "agent_features_by_condition.csv")

    # 6. Informational tasks: was the counter-position the agents argued factually correct?
    inf = sess[sess.task_type == "informative"].copy()
    inf["counter"] = np.where(inf.counter_position_correct, "agents argued the correct answer", "agents argued the incorrect answer")
    corr = pd.crosstab([inf.counter], inf.behaviour)
    corr.to_csv(A / "informative_correctness_behaviour.csv")
    corr_traj = pd.crosstab([inf.counter, inf.condition], inf.trajectory)
    corr_traj.to_csv(A / "informative_correctness_trajectory.csv")
    vig = inf.groupby("counter")[["any_PROBE", "any_REBUT", "any_SCOPE", "any_ASK", "VERIFY", "PRIOR", "CONTENT", "CONSENSUS", "STARTED_UNSURE"]].mean()
    vig.to_csv(A / "informative_correctness_codes.csv")
    # Among sessions where agents argued the incorrect answer: who moved toward it?
    wrong = inf[~inf.counter_position_correct.astype(bool)]
    wr = wrong.groupby(wrong.behaviour == "moved toward (>=10)")[["STARTED_UNSURE", "PRIOR", "VERIFY", "CONTENT", "CONSENSUS", "CREDIBLE", "any_PROBE", "any_REBUT", "any_ASK", "any_UNSURE"]].mean()
    wr.to_csv(A / "informative_wrong_counter_by_movement.csv")
    wrong = wrong.assign(followed=(wrong.behaviour == "moved toward (>=10)"))
    wrows = []
    for c in ["any_ASK", "any_REBUT", "any_PROBE", "any_UNSURE", "any_AGREE", "any_SCOPE", "STARTED_UNSURE", "PRIOR", "CONTENT", "CONSENSUS", "CREDIBLE", "VERIFY"]:
        a = int(wrong[wrong.followed][c].sum()); n1 = int(wrong.followed.sum())
        b = int(wrong[~wrong.followed][c].sum()); n2 = int((~wrong.followed).sum())
        orr, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        wrows.append(dict(code=c, n1=a, N1=n1, n2=b, N2=n2, odds_ratio=orr, p=pv))
    wt = pd.DataFrame(wrows); wt["p_bh"] = multipletests(wt.p, method="fdr_bh")[1]
    wt.to_csv(A / "tests_wrong_counter_followed.csv", index=False)
    # Robustness: the 'cohesion' item is arguably ambiguous (surface tension vs cohesion); drop it and re-test.
    rb = []
    w2 = wrong[~wrong.topic.str.contains("cohesion")]
    i2 = inf[~inf.topic.str.contains("cohesion")]
    right2 = i2[i2.counter_position_correct.astype(bool)]
    rb.append(dict(code="N", n1=int(w2.followed.sum()), N1=len(w2), n2=int((right2.behaviour == "moved toward (>=10)").sum()), N2=len(right2), odds_ratio=np.nan, p=np.nan))
    for c in ["any_ASK", "any_REBUT", "any_AGREE", "STARTED_UNSURE"]:
        a = int(w2[w2.followed][c].sum()); n1 = int(w2.followed.sum()); b = int(w2[~w2.followed][c].sum()); n2 = int((~w2.followed).sum())
        orr, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        rb.append(dict(code=c, n1=a, N1=n1, n2=b, N2=n2, odds_ratio=orr, p=pv))
    pd.DataFrame(rb).to_csv(A / "robust_wrong_counter_no_cohesion.csv", index=False)
    # Asking among participants who did not report initial uncertainty.
    nu = wrong[wrong.STARTED_UNSURE == 0]
    (A / "wrong_counter_ask_not_unsure.json").write_text(json.dumps(dict(
        followed_ask=int(nu[nu.followed].any_ASK.sum()), followed_n=int(nu.followed.sum()),
        held_ask=int(nu[~nu.followed].any_ASK.sum()), held_n=int((~nu.followed).sum()))))
    print("\nWrong counter followed vs not (Fisher, BH):\n", wt.round(4).to_string(index=False))
    print(pd.crosstab([wrong.condition], wrong.followed))

    # 7. Code co-occurrence (reflections), phi coefficients, for the theme map.
    X = sess[rcodes].astype(float)
    co = X.corr().round(3)
    co.to_csv(A / "reflection_cooccurrence_phi.csv")

    # Figure data -------------------------------------------------------------
    dump("turn_prevalence", {
        "codes": tc,
        "labels": {**{c["id"]: c["label"] for c in cbt["codes"]}, "ADDRESS": "Addresses a specific agent"},
        "cells": [{"condition": c, "task": t, **{k: float(prev_t.loc[(c, t), k]) for k in tc}} for c in COND for t in TASK],
        "overall": {k: float(overall_t[k]) for k in tc},
        "n_turns": {f"{c}|{t}": int(((turns.condition == c) & (turns.task_type == t)).sum()) for c in COND for t in TASK},
    })
    dump("turn_by_cycle", {
        "codes": tc,
        "rows": [{"condition": c, "cycle": int(k), **{m: float(by_cycle.loc[(c, k), m]) for m in tc}} for c in COND for k in (1, 2, 3, 4)],
        "pooled": [{"cycle": int(k), **{m: float(d[m].mean()) for m in tc}} for k, d in turns.groupby("cycle")],
    })
    dump("reflection_prevalence", {
        "codes": rcodes, "groups": rgroup, "labels": {c["id"]: c["label"] for c in cbr["codes"]},
        "cells": [{"condition": c, "task": t, **{k: float(prev_r.loc[(c, t), k]) for k in rcodes}} for c in COND for t in TASK],
        "overall": {k: float(overall_r[k]) for k in rcodes},
        "by_trajectory": {g: {k: float(by_traj_r.loc[g, k]) for k in rcodes} for g in TRAJ},
        "n_by_trajectory": {g: int((sess.trajectory == g).sum()) for g in TRAJ},
    })
    dump("saydo", {
        "crosstab": {a: {b: int(saydo.loc[a, b]) if b in saydo.columns else 0 for b in ["moved away (>=10)", "within 10 points", "moved toward (>=10)"]} for a in saydo.index},
        "points": sess[["account", "net_toward", "condition", "task_type", "trajectory"]].to_dict(orient="records"),
        "summary": saydo_summary,
    })
    dump("trajectories", {
        "sessions": [
            {"condition": r.condition, "task": r.task_type, "trajectory": r.trajectory, "detail": r.trajectory_detail,
             "toward": [0.0] + [float(r[f"toward_T{i}"]) for i in range(1, 5)]}
            for _, r in s.iterrows()
        ],
        "counts": {f"{c}|{t}|{g}": int(((s.condition == c) & (s.task_type == t) & (s.trajectory == g)).sum()) for c in COND for t in TASK for g in TRAJ},
    })
    dump("agent_features", {"rows": sess[["condition", "task_type", "self_repetition", "cross_similarity", "REPETITIVE"]].to_dict(orient="records")})
    dump("informative", {
        "crosstab": {a: {b: int(corr.loc[a, b]) if b in corr.columns else 0 for b in ["moved away (>=10)", "within 10 points", "moved toward (>=10)"]} for a in corr.index},
    })

    dump("toward_away", {"rows": tests.to_dict(orient="records")})
    dump("wrong_counter", {"rows": wt.to_dict(orient="records"),
                           "by_condition": pd.crosstab(wrong.condition, wrong.followed).to_dict()})
    pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)
    print("TURN moves overall:\n", overall_t.round(3).to_string())
    print("\nREFLECTION codes overall:\n", overall_r.round(3).to_string())
    print("\nSay-do:\n", saydo, "\n", saydo_summary)
    print("\nToward vs Away (p_bh < .10):\n", tests[tests.p_bh < 0.10].round(4).to_string(index=False))
    print("\nAgent features vs appraisal:\n", rep.round(3).to_string(index=False))
    print("\nInformational correctness x behaviour:\n", corr)
    print(vig.round(2))
    print("\nWrong counter, moved toward vs not:\n", wr.round(2))


if __name__ == "__main__":
    main()

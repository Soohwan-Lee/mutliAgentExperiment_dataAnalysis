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
from statsmodels.stats.contingency_tables import StratifiedTable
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

    # Exploratory association tests: each code vs Toward-vs-Away (2x2 Fisher + task-stratified CMH), BH within family.
    def fisher_family(df: pd.DataFrame, cols: list[str], g1: str, g2: str, family: str, task: str | None = None) -> pd.DataFrame:
        rows = []
        d = df[df.trajectory.isin([g1, g2])]
        if task is not None:
            d = d[d.task_type == task]
        for c in cols:
            a = int(d[(d.trajectory == g1)][c].sum()); b = int((d.trajectory == g1).sum()) - a
            cc = int(d[(d.trajectory == g2)][c].sum()); dd = int((d.trajectory == g2).sum()) - cc
            orr, p = fisher_exact([[a, b], [cc, dd]])
            row = dict(family=family, code=c, n1=a, N1=a + b, n2=cc, N2=cc + dd, odds_ratio=orr, p=p)
            if task is not None:
                row["task"] = task
            rows.append(row)
        r = pd.DataFrame(rows)
        r["p_bh"] = multipletests(r.p, method="fdr_bh")[1]
        return r

    def cmh_family(df: pd.DataFrame, cols: list[str], g1: str, g2: str, family: str) -> pd.DataFrame:
        r = fisher_family(df, cols, g1, g2, family)
        d = df[df.trajectory.isin([g1, g2])]
        cmh_ors, cmh_ps = [], []
        for c in cols:
            tabs = []
            for t in TASK:
                dt = d[d.task_type == t]
                a = int(dt[dt.trajectory == g1][c].sum()); b = int((dt.trajectory == g1).sum()) - a
                cc = int(dt[dt.trajectory == g2][c].sum()); dd = int((dt.trajectory == g2).sum()) - cc
                tabs.append([[a, b], [cc, dd]])
            st = StratifiedTable(tabs)
            with np.errstate(divide="ignore", invalid="ignore"):
                cmh_or = float(st.oddsratio_pooled)
                cmh_p = float(st.test_null_odds().pvalue)
            cmh_ors.append(cmh_or)
            cmh_ps.append(cmh_p)
        r["cmh_or"] = cmh_ors
        r["cmh_p"] = cmh_ps
        r["cmh_p_bh"] = multipletests(r.cmh_p, method="fdr_bh")[1]
        return r

    tests = pd.concat([
        cmh_family(sess, rcodes, "Toward", "Away", "reflection: Toward vs Away"),
        cmh_family(sess, [f"any_{c}" for c in tc], "Toward", "Away", "moves: Toward vs Away"),
    ])
    tests.to_csv(A / "tests_toward_vs_away.csv", index=False)

    tests_by_task = pd.concat([
        fisher_family(sess, rcodes, "Toward", "Away", "reflection: Toward vs Away", task=t) for t in TASK
    ] + [
        fisher_family(sess, [f"any_{c}" for c in tc], "Toward", "Away", "moves: Toward vs Away", task=t) for t in TASK
    ])
    tests_by_task.to_csv(A / "tests_toward_vs_away_by_task.csv", index=False)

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
    # Keep STRENGTHENED=1 separate from pure "reports no change" (UNMOVED=1, MOVED=0, STRENGTHENED=0).
    unmoved = sess[sess.account == "reports no change"]
    unmoved_away = unmoved[unmoved.behaviour == "moved away (>=10)"]
    firmer = sess[sess.account.isin(["reports firmer", "reports no change / firmer"])]
    saydo_summary = dict(
        n_reports_no_change=int(len(unmoved)),
        n_of_those_moved_toward=int((unmoved.behaviour == "moved toward (>=10)").sum()),
        n_of_those_moved_away=int(len(unmoved_away)),
        n_of_those_within=int((unmoved.behaviour == "within 10 points").sum()),
        pct_no_change_moved_away=float((unmoved.behaviour == "moved away (>=10)").mean()),
        median_abs_net_of_those=float(unmoved.net_toward.abs().median()),
        n_no_change_away_same_sign=int(((unmoved_away.op_T0 * unmoved_away.op_T4) > 0).sum()),
        median_abs_T0_no_change_away=float(unmoved_away.op_T0.abs().median()),
        median_abs_T4_no_change_away=float(unmoved_away.op_T4.abs().median()),
        n_reports_firmer_all=int(len(firmer)),
        n_firmer_moved_away=int((firmer.behaviour == "moved away (>=10)").sum()),
        n_firmer_within=int((firmer.behaviour == "within 10 points").sum()),
        n_firmer_moved_toward=int((firmer.behaviour == "moved toward (>=10)").sum()),
        n_reports_change=int((sess.account == "reports change").sum()),
        n_reports_change_but_within_band_or_away=int(((sess.account == "reports change") & (sess.behaviour != "moved toward (>=10)")).sum()),
    )
    # In-chat SHIFT vs slider: did those who said they changed their mind in chat move toward?
    shift_sessions = sess[sess.any_SHIFT == 1]
    saydo_summary["n_sessions_with_chat_SHIFT"] = int(len(shift_sessions))
    saydo_summary["chat_SHIFT_moved_toward"] = int((shift_sessions.behaviour == "moved toward (>=10)").sum())
    (A / "saydo_summary.json").write_text(json.dumps(saydo_summary, indent=1))

    # 5. Agent behaviour vs appraisals: condition x task demeaned comparisons + per-condition breakdown.
    rep = []
    for code in ["REPETITIVE", "UNRESPONSIVE", "AGENDA"]:
        for m in ["self_repetition", "cross_similarity"]:
            m_resid = sess[m] - sess.groupby(["condition", "task_type"])[m].transform("mean")
            x_raw = sess[sess[code] == 1][m].dropna(); y_raw = sess[sess[code] == 0][m].dropna()
            x = m_resid[sess[code] == 1].dropna(); y = m_resid[sess[code] == 0].dropna()
            u = mannwhitneyu(x, y, alternative="two-sided")
            rep.append(dict(code=code, metric=m, n_yes=len(x), median_yes=x_raw.median(), n_no=len(y), median_no=y_raw.median(),
                            resid_median_yes=x.median(), resid_median_no=y.median(),
                            rank_biserial=2 * u.statistic / (len(x) * len(y)) - 1,  # >0: higher in coded sessions
                            p=u.pvalue))
    rep = pd.DataFrame(rep)
    rep["p_bh"] = multipletests(rep.p, method="fdr_bh")[1]
    rep.to_csv(A / "agent_features_vs_appraisal.csv", index=False)

    rep_cond = []
    for cond in COND:
        sc = sess[sess.condition == cond]
        for code in ["REPETITIVE", "UNRESPONSIVE", "AGENDA"]:
            for m in ["self_repetition", "cross_similarity"]:
                x = sc[sc[code] == 1][m].dropna(); y = sc[sc[code] == 0][m].dropna()
                if len(x) and len(y):
                    u = mannwhitneyu(x, y, alternative="two-sided")
                    rb = 2 * u.statistic / (len(x) * len(y)) - 1
                    pv = u.pvalue
                    med_y, med_n = x.median(), y.median()
                else:
                    rb, pv, med_y, med_n = np.nan, np.nan, np.nan, np.nan
                rep_cond.append(dict(condition=cond, code=code, metric=m, n_yes=len(x), median_yes=med_y,
                                     n_no=len(y), median_no=med_n, rank_biserial=rb, p=pv))
    pd.DataFrame(rep_cond).to_csv(A / "agent_features_vs_appraisal_by_cond.csv", index=False)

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

    # T0 == 0 breakdown in informational tasks.
    wrong = inf[~inf.counter_position_correct.astype(bool)].copy()
    wrong["followed"] = wrong.behaviour == "moved toward (>=10)"
    right = inf[inf.counter_position_correct.astype(bool)].copy()
    right["followed"] = right.behaviour == "moved toward (>=10)"
    (A / "inf_tzero_summary.json").write_text(json.dumps(dict(
        n_inf_sessions=int(len(inf)),
        n_inf_tzero=int((inf.op_T0 == 0).sum()),
        n_wrong_tzero=int((wrong.op_T0 == 0).sum()),
        n_wrong_tzero_followed=int((wrong.followed & (wrong.op_T0 == 0)).sum()),
        n_right_tzero=int((right.op_T0 == 0).sum()),
    ), indent=1))

    # Among sessions where agents argued the incorrect answer: who moved toward it?
    wr = wrong.groupby("followed")[["STARTED_UNSURE", "PRIOR", "VERIFY", "CONTENT", "CONSENSUS", "CREDIBLE", "any_PROBE", "any_REBUT", "any_ASK", "any_UNSURE"]].mean()
    wr.to_csv(A / "informative_wrong_counter_by_movement.csv")
    wrows = []
    for c in ["any_ASK", "any_REBUT", "any_PROBE", "any_UNSURE", "any_AGREE", "any_SCOPE", "STARTED_UNSURE", "PRIOR", "CONTENT", "CONSENSUS", "CREDIBLE", "VERIFY"]:
        a = int(wrong[wrong.followed][c].sum()); n1 = int(wrong.followed.sum())
        b = int(wrong[~wrong.followed][c].sum()); n2 = int((~wrong.followed).sum())
        orr, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        wrows.append(dict(code=c, n1=a, N1=n1, n2=b, N2=n2, odds_ratio=orr, p=pv))
    wt = pd.DataFrame(wrows); wt["p_bh"] = multipletests(wt.p, method="fdr_bh")[1]
    wt.to_csv(A / "tests_wrong_counter_followed.csv", index=False)

    # Right-counter followed vs not (to check whether ASK also predicts following when agents are right).
    rrows = []
    for c in ["any_ASK", "any_REBUT", "any_AGREE", "STARTED_UNSURE", "VERIFY"]:
        a = int(right[right.followed][c].sum()); n1 = int(right.followed.sum())
        b = int(right[~right.followed][c].sum()); n2 = int((~right.followed).sum())
        orr, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
        rrows.append(dict(code=c, n1=a, N1=n1, n2=b, N2=n2, odds_ratio=orr, p=pv))
    rt = pd.DataFrame(rrows); rt["p_bh"] = multipletests(rt.p, method="fdr_bh")[1]
    rt.to_csv(A / "tests_right_counter_followed.csv", index=False)

    # Sensitivity checks for wrong-counter sessions.
    def sensitivity_wrong(sub_wrong: pd.DataFrame, sub_right: pd.DataFrame) -> pd.DataFrame:
        rows_s = []
        cols_s = ["any_ASK", "any_REBUT", "any_AGREE", "STARTED_UNSURE"]
        for c in cols_s:
            a = int(sub_wrong[sub_wrong.followed][c].sum()); n1 = int(sub_wrong.followed.sum())
            b = int(sub_wrong[~sub_wrong.followed][c].sum()); n2 = int((~sub_wrong.followed).sum())
            orr, pv = fisher_exact([[a, n1 - a], [b, n2 - b]])
            rows_s.append(dict(code=c, n1=a, N1=n1, n2=b, N2=n2, odds_ratio=orr, p=pv))
        df_s = pd.DataFrame(rows_s)
        df_s["p_bh"] = multipletests(df_s.p, method="fdr_bh")[1]
        n_row = pd.DataFrame([dict(code="N", n1=int(sub_wrong.followed.sum()), N1=len(sub_wrong),
                                   n2=int(sub_right.followed.sum()), N2=len(sub_right),
                                   odds_ratio=np.nan, p=np.nan, p_bh=np.nan)])
        return pd.concat([n_row, df_s], ignore_index=True)

    # 6a. Drop cohesion (arguable truth value).
    w_no_coh = wrong[~wrong.topic.str.contains("cohesion")]
    r_no_coh = right[~right.topic.str.contains("cohesion")]
    sensitivity_wrong(w_no_coh, r_no_coh).to_csv(A / "robust_wrong_counter_no_cohesion.csv", index=False)

    # 6b. Drop BOTH cohesion and Thomas Edison (ambiguous phrasing).
    w_no_amb = wrong[~wrong.topic.str.contains("cohesion|Edison")]
    r_no_amb = right[~right.topic.str.contains("cohesion|Edison")]
    sensitivity_wrong(w_no_amb, r_no_amb).to_csv(A / "robust_wrong_counter_no_ambiguous.csv", index=False)

    # 6c. Drop T0 == 0 sessions.
    w_no_tz = wrong[wrong.op_T0 != 0]
    r_no_tz = right[right.op_T0 != 0]
    sensitivity_wrong(w_no_tz, r_no_tz).to_csv(A / "robust_wrong_counter_no_tzero.csv", index=False)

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

    # 8. Sensitivity check excluding the dev split (val + rest, n=190) and corpus checks.
    nd = sess[sess.split != "dev"]
    dev_ex_moves = cmh_family(nd, ["any_REBUT", "any_AGREE", "any_SHIFT", "any_ASK"], "Toward", "Away", "moves: dev-excluded")
    dev_ex_refl = cmh_family(nd, ["CONTENT", "PRIOR", "WEAK", "UNMOVED", "MOVED"], "Toward", "Away", "reflection: dev-excluded")
    nd_wrong = nd[(nd.task_type == "informative") & (~nd.counter_position_correct.astype(bool))].copy()
    nd_wrong["followed"] = nd_wrong.behaviour == "moved toward (>=10)"
    a = int(nd_wrong[nd_wrong.followed].any_ASK.sum()); n1 = int(nd_wrong.followed.sum())
    b = int(nd_wrong[~nd_wrong.followed].any_ASK.sum()); n2 = int((~nd_wrong.followed).sum())
    orr_w, p_w = fisher_exact([[a, n1 - a], [b, n2 - b]])
    dev_ex_wrong = pd.DataFrame([dict(family="wrong_counter: dev-excluded", code="any_ASK", n1=a, N1=n1, n2=b, N2=n2,
                                      odds_ratio=orr_w, p=p_w, p_bh=np.nan, cmh_or=np.nan, cmh_p=np.nan, cmh_p_bh=np.nan)])
    pd.concat([dev_ex_moves, dev_ex_refl, dev_ex_wrong], ignore_index=True).to_csv(A / "dev_excluded_check.csv", index=False)

    c1 = turns[turns.cycle == 1]
    cnt_turns = turns.groupby(["participant_no", "task_type"]).size()
    (A / "corpus_checks.json").write_text(json.dumps(dict(
        c1_CONCEDE_n=int(c1["CONCEDE"].sum()),
        c1_PROBE_n=int(c1["PROBE"].sum()),
        c1_SCOPE_n=int(c1["SCOPE"].sum()),
        n_sessions_not_4_turns=int((cnt_turns != 4).sum()),
    ), indent=1))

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

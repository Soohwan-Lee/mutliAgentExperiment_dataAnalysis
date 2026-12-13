"""Process-level analyses of the chat: what happened to opinions around each move.

Timeline of a cycle k (1-4): the participant writes turn k -> the agents reply -> the participant
reports opinion T_k. Turn k therefore responds to the agents' replies of cycle k-1, and the update
D_k = T_k - T_{k-1} (oriented so that positive = toward the counter-position) follows the agents'
answer to turn k.

  A. Turn-level: mean D_k after turns with and without each move, and D_{k-1} before them
     (does a move precede movement, or follow it?). Linear GEE with participant clusters.
  B. Wrong vs correct counter-position (informational): D_k after asking.
  C. Diffusion switch: the first supporting agent switches in the agents' cycle-3 reply, the second
     in cycle 4. Compare Diffusion with Minority (same agents until the switch) on D_3, D_4 and on
     the moves in turn 4 (the first turn written after seeing a switch).
  D. Agent-side semantic measures vs appraisal codes (demeaned within condition x task).
  E. Participant-clustered robustness (GEE logistic) for the main Toward-Away contrasts.

Outputs: outputs/analysis/process_*.csv, outputs/analysis/process_numbers.json,
         outputs/figure_data/process.json
Run from qualitative/:  uv run python src/13_process_analysis.py
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parents[1]
A = HERE / "outputs" / "analysis"
FIG = HERE / "outputs" / "figure_data"
MOVES = ["ASK", "PROBE", "REBUT", "CONCEDE", "QUALIFY", "AGREE", "SHIFT", "UNSURE", "CALLOUT", "SCOPE", "ADDRESS"]
NUM: dict[str, str] = {}


def fp(p: float) -> str:
    return "$<$\\,.001" if p < 0.001 else "$=$\\," + f"{p:.3f}".lstrip("0")


def f1(x: float) -> str:
    return f"{x:.1f}".replace("-", "$-$")


def gee_linear(df: pd.DataFrame, formula: str, term: str) -> tuple[float, float, float, float]:
    m = smf.gee(formula, groups="participant_no", data=df, family=sm.families.Gaussian(),
                cov_struct=sm.cov_struct.Exchangeable()).fit()
    lo, hi = m.conf_int().loc[term]
    return m.params[term], lo, hi, m.pvalues[term]


def main() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("")
    lt = pd.read_csv(HERE / "outputs" / "labels_turns.csv")
    t = t.merge(lt, on="unit_id")
    t["ADDRESS"] = t.text.str.contains(r"\bagent\s*[123]\b|\bA[123]\b", case=False, regex=True).astype(int)
    key = ["participant_no", "task_type"]
    t = t.drop(columns=["counter_dir"])
    s_ = s[key + ["counter_dir", "counter_position_correct", "trajectory", "conf_T0"] + [f"op_T{k}" for k in range(5)]]
    t = t.merge(s_, on=key)
    t["D"] = [r.counter_dir * (r[f"op_T{r.cycle}"] - r[f"op_T{r.cycle - 1}"]) for _, r in t.iterrows()]
    t["Dprev"] = [r.counter_dir * (r[f"op_T{r.cycle - 1}"] - r[f"op_T{r.cycle - 2}"]) if r.cycle >= 2 else np.nan
                  for _, r in t.iterrows()]
    t["info"] = (t.task_type == "informative").astype(int)
    t["room"] = [50.0 - r.counter_dir * r[f"op_T{r.cycle - 1}"] for _, r in t.iterrows()]
    t["conf_z"] = (t.conf_T0 - t.conf_T0.mean()) / t.conf_T0.std()
    t["ext_z"] = (t.op_T0.abs() - t.op_T0.abs().mean()) / t.op_T0.abs().std()
    t["room_z"] = (t.room - t.room.mean()) / t.room.std()

    # ---- A. turn-level: update after vs before each move ----------------------------------------
    rows = []
    for mv in MOVES:
        d = t if mv not in ("REBUT", "CONCEDE", "AGREE", "SHIFT", "CALLOUT") else t[t.cycle >= 2]
        after = gee_linear(d, f"D ~ {mv} + info + C(cycle)", mv)
        dd = d[d.cycle >= 2]
        before = gee_linear(dd, f"Dprev ~ {mv} + info + C(cycle)", mv)
        rows.append(dict(move=mv, n_with=int(d[mv].sum()),
                         mean_after_with=d.loc[d[mv] == 1, "D"].mean(), mean_after_without=d.loc[d[mv] == 0, "D"].mean(),
                         b_after=after[0], lo_after=after[1], hi_after=after[2], p_after=after[3],
                         mean_before_with=dd.loc[dd[mv] == 1, "Dprev"].mean(), mean_before_without=dd.loc[dd[mv] == 0, "Dprev"].mean(),
                         b_before=before[0], lo_before=before[1], hi_before=before[2], p_before=before[3]))
    tl = pd.DataFrame(rows)
    tl["p_after_bh11"] = multipletests(tl["p_after"], method="fdr_bh")[1]
    tl["p_before_bh11"] = multipletests(tl["p_before"], method="fdr_bh")[1]
    p22 = multipletests(list(tl["p_after"]) + list(tl["p_before"]), method="fdr_bh")[1]
    tl["p_after_bh22"] = p22[:len(tl)]
    tl["p_before_bh22"] = p22[len(tl):]
    tl.to_csv(A / "process_turn_level.csv", index=False)
    for _, r in tl.iterrows():
        for w in ("after", "before"):
            NUM[f"tl:{r.move}:{w}:b"] = f1(r[f"b_{w}"]); NUM[f"tl:{r.move}:{w}:p"] = fp(r[f"p_{w}"])
            NUM[f"tl:{r.move}:{w}:pbh11"] = fp(r[f"p_{w}_bh11"]); NUM[f"tl:{r.move}:{w}:pbh"] = fp(r[f"p_{w}_bh22"])
            NUM[f"tl:{r.move}:{w}:lo"] = f1(r[f"lo_{w}"]); NUM[f"tl:{r.move}:{w}:hi"] = f1(r[f"hi_{w}"])
            NUM[f"tl:{r.move}:{w}:with"] = f1(r[f"mean_{w}_with"]); NUM[f"tl:{r.move}:{w}:without"] = f1(r[f"mean_{w}_without"])
        NUM[f"tl:{r.move}:n"] = str(r.n_with)
    NUM["tl:meanD"] = f1(t.D.mean())
    # UNSURE cycle concentration check
    u_c1 = int(t.loc[t.cycle == 1, "UNSURE"].sum())
    u_tot = int(t["UNSURE"].sum())
    NUM["tl:UNSURE:c1n"] = str(u_c1)
    NUM["tl:UNSURE:c1pct"] = str(int(round(100 * u_c1 / u_tot)))
    _, _, _, p_uc1 = gee_linear(t[t.cycle == 1], "D ~ UNSURE + info", "UNSURE")
    _, _, _, p_uc24 = gee_linear(t[t.cycle >= 2], "D ~ UNSURE + info + C(cycle)", "UNSURE")
    NUM["tl:UNSURE:c1:p"] = fp(p_uc1)
    NUM["tl:UNSURE:c24:p"] = fp(p_uc24)

    # ---- B. informational: asking and the next update, by correctness ---------------------------
    inf = t[t["info"] == 1]
    brows = []
    for corr, d in inf.groupby("counter_position_correct"):
        tag = "right" if corr else "wrong"
        b, lo, hi, p = gee_linear(d, "D ~ ASK + C(cycle)", "ASK")
        ask_s = d.loc[d.ASK == 1, "D"]
        no_s = d.loc[d.ASK == 0, "D"]
        brows.append(dict(counter=tag, n_turns=len(d), n_ask=int(d.ASK.sum()), D_ask=ask_s.mean(),
                          D_ask_se=ask_s.sem(), D_noask=no_s.mean(), D_noask_se=no_s.sem(),
                          b=b, lo=lo, hi=hi, p=p))
        NUM[f"ask:{tag}:Dask"] = f1(ask_s.mean()); NUM[f"ask:{tag}:Dno"] = f1(no_s.mean())
        NUM[f"ask:{tag}:Dask_se"] = f1(ask_s.sem()); NUM[f"ask:{tag}:Dno_se"] = f1(no_s.sem())
        NUM[f"ask:{tag}:b"] = f1(b); NUM[f"ask:{tag}:p"] = fp(p); NUM[f"ask:{tag}:nask"] = str(int(d.ASK.sum()))
        NUM[f"ask:{tag}:lo"] = f1(lo); NUM[f"ask:{tag}:hi"] = f1(hi)
        # share of ask turns followed by a toward update of >= 5 points
        NUM[f"ask:{tag}:pctfollow"] = str(int(round(100 * (ask_s >= 5).mean())))
        NUM[f"ask:{tag}:pctfollowno"] = str(int(round(100 * (no_s >= 5).mean())))
    pd.DataFrame(brows).to_csv(A / "process_ask_by_correctness.csv", index=False)

    # ---- C. Diffusion switch vs Minority -------------------------------------------------------
    crow = []
    sess = s.copy()
    for k in range(1, 5):
        sess[f"D{k}"] = sess.counter_dir * (sess[f"op_T{k}"] - sess[f"op_T{k - 1}"])
    for cond, d in sess.groupby("condition"):
        for k in range(1, 5):
            crow.append(dict(condition=cond, cycle=k, meanD=d[f"D{k}"].mean(), sem=d[f"D{k}"].sem(),
                             pct_toward=(d[f"D{k}"] > 0).mean(), pct_away=(d[f"D{k}"] < 0).mean(), n=len(d)))
    cyc = pd.DataFrame(crow)
    cyc.to_csv(A / "process_update_by_cycle.csv", index=False)
    dm = sess[sess.condition.isin(["Diffusion", "Minority"])].copy()
    dm["is_dif"] = (dm.condition == "Diffusion").astype(int)
    dm["info"] = (dm.task_type == "informative").astype(int)
    for k in (1, 2, 3, 4):
        x, y = dm.loc[dm.condition == "Diffusion", f"D{k}"], dm.loc[dm.condition == "Minority", f"D{k}"]
        u = mannwhitneyu(x, y)
        gb, glo, ghi, gp = gee_linear(dm, f"D{k} ~ is_dif + info", "is_dif")
        NUM[f"sw:D{k}:dif"] = f1(x.mean()); NUM[f"sw:D{k}:min"] = f1(y.mean()); NUM[f"sw:D{k}:p"] = fp(u.pvalue)
        NUM[f"sw:D{k}:geeb"] = f1(gb); NUM[f"sw:D{k}:geep"] = fp(gp)
        NUM[f"sw:D{k}:diftoward"] = str(int(round(100 * (x > 0).mean()))); NUM[f"sw:D{k}:mintoward"] = str(int(round(100 * (y > 0).mean())))
        NUM[f"sw:D{k}:difaway"] = str(int(round(100 * (x < 0).mean()))); NUM[f"sw:D{k}:minaway"] = str(int(round(100 * (y < 0).mean())))
    NUM["sw:D12:dif"] = f1(dm.loc[dm.condition == "Diffusion", ["D1", "D2"]].mean(axis=1).mean())
    NUM["sw:D12:min"] = f1(dm.loc[dm.condition == "Minority", ["D1", "D2"]].mean(axis=1).mean())
    # Direct subgroup check: Diffusion sessions that coded SWITCH_DOUBT
    lr_sub = pd.read_csv(HERE / "outputs" / "labels_reflections.csv")
    lr_sub["participant_no"] = lr_sub.unit_id.str[1:4].astype(int)
    lr_sub["task_type"] = np.where(lr_sub.unit_id.str[4] == "I", "informative", "normative")
    dif_r = sess[sess.condition == "Diffusion"].merge(lr_sub[["participant_no", "task_type", "SWITCH_DOUBT"]],
                                                      on=["participant_no", "task_type"])
    dif_r["net_toward"] = dif_r.counter_dir * (dif_r.op_T4 - dif_r.op_T0)
    dbt = dif_r[dif_r.SWITCH_DOUBT == 1]
    NUM["sw:doubt:n"] = str(len(dbt))
    NUM["sw:doubt:D3med"] = f1(dbt.D3.median()); NUM["sw:doubt:D4med"] = f1(dbt.D4.median())
    NUM["sw:doubt:netmed"] = f1(dbt.net_toward.median()); NUM["sw:doubt:netmean"] = f1(dbt.net_toward.mean())
    NUM["sw:doubt:nneg"] = str(int((dbt.net_toward < 0).sum()))
    NUM["sw:doubt:npos"] = str(int((dbt.net_toward > 0).sum()))
    NUM["sw:doubt:D4toward"] = str(int((dbt.D4 > 0).sum()))
    pd.DataFrame([dict(
        subgroup="Diffusion_SWITCH_DOUBT", n=len(dbt),
        D3_mean=dbt.D3.mean(), D3_median=dbt.D3.median(),
        D4_mean=dbt.D4.mean(), D4_median=dbt.D4.median(),
        net_mean=dbt.net_toward.mean(), net_median=dbt.net_toward.median(),
        n_net_neg=int((dbt.net_toward < 0).sum()), n_net_zero=int((dbt.net_toward == 0).sum()),
        n_net_pos=int((dbt.net_toward > 0).sum()), n_D4_toward=int((dbt.D4 > 0).sum()),
    )]).to_csv(A / "process_diffusion_doubt.csv", index=False)
    t4 = t[(t.cycle == 4) & t.condition.isin(["Diffusion", "Minority"])]
    t3 = t[(t.cycle <= 3) & t.condition.isin(["Diffusion", "Minority"])]
    mrow = []
    for mv in MOVES:
        a = t4.groupby("condition")[mv].agg(["sum", "count"])
        tab = [[a.loc["Diffusion", "sum"], a.loc["Diffusion", "count"] - a.loc["Diffusion", "sum"]],
               [a.loc["Minority", "sum"], a.loc["Minority", "count"] - a.loc["Minority", "sum"]]]
        orr, p = fisher_exact(tab)
        pre = t3.groupby("condition")[mv].mean()
        mrow.append(dict(move=mv, dif_t4=a.loc["Diffusion", "sum"] / a.loc["Diffusion", "count"],
                         min_t4=a.loc["Minority", "sum"] / a.loc["Minority", "count"], p=p,
                         dif_t13=pre["Diffusion"], min_t13=pre["Minority"]))
        NUM[f"sw:{mv}:dif4"] = str(int(round(100 * mrow[-1]["dif_t4"]))); NUM[f"sw:{mv}:min4"] = str(int(round(100 * mrow[-1]["min_t4"])))
        NUM[f"sw:{mv}:dif13"] = str(int(round(100 * pre["Diffusion"]))); NUM[f"sw:{mv}:min13"] = str(int(round(100 * pre["Minority"])))
        NUM[f"sw:{mv}:p"] = fp(p)
    sw = pd.DataFrame(mrow)
    sw.to_csv(A / "process_switch_moves.csv", index=False)
    NUM["sw:n4"] = str(len(t4[t4.condition == "Diffusion"]))

    # ---- D. semantic agent measures vs appraisals ----------------------------------------------
    sem = pd.read_csv(HERE / "data" / "agent_features_semantic.csv")
    lex = pd.read_csv(HERE / "data" / "agent_features.csv")
    lr = pd.read_csv(HERE / "outputs" / "labels_reflections.csv")
    lr["participant_no"] = lr.unit_id.str[1:4].astype(int)
    lr["task_type"] = np.where(lr.unit_id.str[4] == "I", "informative", "normative")
    f = sem.merge(lex, on=["participant_no", "task_type", "condition"]).merge(lr, on=["participant_no", "task_type"])
    metrics = ["sem_self_repetition", "sem_cross_similarity", "sem_recycling", "sem_responsiveness",
               "self_repetition", "cross_similarity"]
    drow = []
    for m in metrics:
        f[m + "_dm"] = f[m] - f.groupby(["condition", "task_type"])[m].transform("mean")
        for code in ("REPETITIVE", "UNRESPONSIVE"):
            x, y = f.loc[f[code] == 1, m + "_dm"].dropna(), f.loc[f[code] == 0, m + "_dm"].dropna()
            u = mannwhitneyu(x, y)
            r = 1 - 2 * u.statistic / (len(x) * len(y))
            rng = np.random.default_rng(13)
            bs = []
            for _ in range(2000):
                xb, yb = rng.choice(x.values, len(x)), rng.choice(y.values, len(y))
                bs.append(-(1 - 2 * mannwhitneyu(xb, yb).statistic / (len(xb) * len(yb))))
            drow.append(dict(code=code, metric=m, n1=len(x), n0=len(y), r_rb=-r, lo=np.percentile(bs, 2.5),
                             hi=np.percentile(bs, 97.5), p=u.pvalue))
            NUM[f"semrep:{code}:{m}:r"] = f"{-r:.2f}".replace("-", "$-$"); NUM[f"semrep:{code}:{m}:p"] = fp(u.pvalue)
    # Benjamini-Hochberg over the whole family (6 measures x 2 appraisal codes)
    pb = multipletests([d["p"] for d in drow], method="fdr_bh")[1]
    for d, q in zip(drow, pb):
        d["p_bh"] = q
        NUM[f"semrep:{d['code']}:{d['metric']}:pbh"] = fp(q)
    pd.DataFrame(drow).to_csv(A / "process_semantic_vs_appraisal.csv", index=False)
    byc = f.groupby(["condition", "task_type"])[metrics].mean()
    for (c, tt), r in byc.iterrows():
        for m in metrics[:4]:
            NUM[f"sem:{c}:{tt}:{m}"] = f"{r[m]:.2f}"
    NUM["sem:corr:self"] = f"{f.self_repetition.corr(f.sem_self_repetition):.2f}"
    NUM["sem:corr:cross"] = f"{f.cross_similarity.corr(f.sem_cross_similarity):.2f}"
    # agents' stance recycling: Majority vs Minority opposing side
    for c in ("Majority", "Minority", "Diffusion"):
        NUM[f"sem:{c}:recycling"] = f"{f.loc[f.condition == c, 'sem_recycling'].mean():.2f}"

    # ---- E. participant-clustered robustness for Toward vs Away ------------------------------------
    st = pd.read_csv(A / "session_table.csv")
    st = st[st.trajectory.isin(["Toward", "Away"])].copy()
    st["toward"] = (st.trajectory == "Toward").astype(int)
    st["info"] = (st.task_type == "informative").astype(int)
    erow = []
    for col in [c for c in st.columns if c.startswith("any_")] + ["CONTENT", "PRIOR", "WEAK", "CREDIBLE", "UNMOVED", "MOVED"]:
        if col not in st or st[col].nunique() < 2:
            continue
        try:
            m = smf.gee(f"{col} ~ toward + info", groups="participant_no", data=st,
                        family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable()).fit()
            erow.append(dict(code=col, or_=float(np.exp(m.params["toward"])), p=float(m.pvalues["toward"])))
        except Exception as e:  # noqa: BLE001
            erow.append(dict(code=col, or_=np.nan, p=np.nan, err=str(e)[:60]))
    ge = pd.DataFrame(erow)
    ge["family"] = np.where(ge.code.str.startswith("any_"), "moves", "reflections")
    ge["p_bh"] = np.nan
    for fam, idx in ge.groupby("family").groups.items():
        valid = ge.loc[idx, "p"].notna()
        if valid.any():
            ge.loc[valid.index[valid], "p_bh"] = multipletests(ge.loc[valid.index[valid], "p"], method="fdr_bh")[1]
    ge.to_csv(A / "process_gee_toward_away.csv", index=False)
    for _, r in ge.iterrows():
        NUM[f"gee:{r.code}:or"] = f"{r.or_:.1f}"; NUM[f"gee:{r.code}:p"] = fp(r.p)
        if pd.notna(r.p_bh):
            NUM[f"gee:{r.code}:pbh"] = fp(r.p_bh)
    NUM["gee:nparts"] = str(st.participant_no.nunique()); NUM["gee:nsess"] = str(len(st))
    NUM["gee:nboth"] = str(int((st.groupby("participant_no").size() == 2).sum()))

    # ---- F. baseline confidence and initial extremity robustness checks -------------------------
    st["conf_z"] = (st.conf_T0 - st.conf_T0.mean()) / st.conf_T0.std()
    st["ext_z"] = (st.op_T0.abs() - st.op_T0.abs().mean()) / st.op_T0.abs().std()
    f1_rows = []
    for col in ["any_REBUT", "any_AGREE", "any_SHIFT", "any_ASK", "CONTENT", "WEAK", "PRIOR"]:
        m = smf.gee(f"{col} ~ toward + info + conf_z + ext_z", groups="participant_no", data=st,
                    family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable()).fit()
        f1_rows.append(dict(code=col, family="moves" if col.startswith("any_") else "reflections",
                            or_=float(np.exp(m.params["toward"])), p=float(m.pvalues["toward"])))
    f1_df = pd.DataFrame(f1_rows)
    f1_df["p_bh"] = np.nan
    for fam, idx in f1_df.groupby("family").groups.items():
        f1_df.loc[idx, "p_bh"] = multipletests(f1_df.loc[idx, "p"], method="fdr_bh")[1]
    f1_df.to_csv(A / "process_conf_toward_away.csv", index=False)
    for _, r in f1_df.iterrows():
        NUM[f"conf:ta:{r.code}:or"] = f"{r.or_:.1f}"
        NUM[f"conf:ta:{r.code}:p"] = fp(r.p)
        NUM[f"conf:ta:{r.code}:pbh"] = fp(r.p_bh)

    st_all = pd.read_csv(A / "session_table.csv")
    wc = st_all[(st_all.task_type == "informative") & (~st_all.counter_position_correct.astype(bool))].copy()
    wc["followed"] = (wc.net_toward >= 10).astype(int)
    wc["conf_z"] = (wc.conf_T0 - wc.conf_T0.mean()) / wc.conf_T0.std()
    wc["ext_z"] = (wc.op_T0.abs() - wc.op_T0.abs().mean()) / wc.op_T0.abs().std()
    f2_rows = []
    for col in ["any_ASK", "any_AGREE", "any_REBUT", "STARTED_UNSURE"]:
        try:
            m = smf.logit(f"followed ~ {col} + conf_z + ext_z", data=wc).fit(disp=False)
            f2_rows.append(dict(code=col, or_=float(np.exp(m.params[col])), p=float(m.pvalues[col])))
        except Exception as e:  # noqa: BLE001
            f2_rows.append(dict(code=col, or_=np.nan, p=np.nan, err=str(e)[:60]))
    f2_df = pd.DataFrame(f2_rows)
    valid = f2_df.p.notna()
    f2_df["p_bh"] = np.nan
    if valid.any():
        f2_df.loc[valid, "p_bh"] = multipletests(f2_df.loc[valid, "p"], method="fdr_bh")[1]
    f2_df.to_csv(A / "process_conf_wrong_counter.csv", index=False)
    for _, r in f2_df.iterrows():
        NUM[f"conf:wc:{r.code}:or"] = "--" if pd.isna(r.or_) else f"{r.or_:.1f}"
        NUM[f"conf:wc:{r.code}:p"] = "--" if pd.isna(r.p) else fp(r.p)
        NUM[f"conf:wc:{r.code}:pbh"] = "--" if pd.isna(r.p_bh) else fp(r.p_bh)
    u_conf = mannwhitneyu(wc.loc[wc.followed == 1, "conf_T0"], wc.loc[wc.followed == 0, "conf_T0"])
    u_ext = mannwhitneyu(wc.loc[wc.followed == 1, "op_T0"].abs(), wc.loc[wc.followed == 0, "op_T0"].abs())
    NUM["conf:wc:conf:medfol"] = f1(wc.loc[wc.followed == 1, "conf_T0"].median())
    NUM["conf:wc:conf:medheld"] = f1(wc.loc[wc.followed == 0, "conf_T0"].median())
    NUM["conf:wc:conf:p"] = fp(u_conf.pvalue)
    NUM["conf:wc:ext:medfol"] = f1(wc.loc[wc.followed == 1, "op_T0"].abs().median())
    NUM["conf:wc:ext:medheld"] = f1(wc.loc[wc.followed == 0, "op_T0"].abs().median())
    NUM["conf:wc:ext:p"] = fp(u_ext.pvalue)

    f3_specs = [("REBUT", "before"), ("SHIFT", "before"), ("AGREE", "before"),
                ("UNSURE", "after"), ("ASK", "after"), ("SHIFT", "after")]
    f3_rows = []
    for mv, w in f3_specs:
        d = t if mv not in ("REBUT", "CONCEDE", "AGREE", "SHIFT", "CALLOUT") else t[t.cycle >= 2]
        if w == "before":
            dd = d[d.cycle >= 2]
            res = gee_linear(dd, f"Dprev ~ {mv} + info + C(cycle) + conf_z + ext_z", mv)
        else:
            dd = d
            res = gee_linear(dd, f"D ~ {mv} + info + C(cycle) + conf_z + ext_z + room_z", mv)
        f3_rows.append(dict(move=mv, direction=w, b=res[0], lo=res[1], hi=res[2], p=res[3]))
        NUM[f"conf:tl:{mv}:{w}:b"] = f1(res[0])
        NUM[f"conf:tl:{mv}:{w}:p"] = fp(res[3])
    f3_df = pd.DataFrame(f3_rows)
    f3_df.to_csv(A / "process_conf_turn_level.csv", index=False)

    for tt in ("informative", "normative"):
        sub = st_all[st_all.task_type == tt]
        rho, rp = spearmanr(sub.conf_T0, sub.net_toward.abs())
        NUM[f"conf:rho:{tt}"] = f"{rho:.2f}".replace("-", r"\ensuremath{-}")
        NUM[f"conf:rho:{tt}:p"] = fp(rp)
        for tr in ("Toward", "Away", "Mixed"):
            NUM[f"conf:mean:{tt}:{tr}"] = f1(sub.loc[sub.trajectory == tr, "conf_T0"].mean())

    (A / "process_numbers.json").write_text(json.dumps(NUM, indent=1))
    FIG.mkdir(exist_ok=True)
    (FIG / "process.json").write_text(json.dumps({
        "turn_level": tl.to_dict(orient="records"),
        "ask_by_correctness": pd.DataFrame(brows).to_dict(orient="records"),
        "update_by_cycle": cyc.to_dict(orient="records"),
        "switch_moves": sw.to_dict(orient="records"),
        "semantic": f[["condition", "task_type", "REPETITIVE", "sem_self_repetition", "self_repetition",
                       "sem_cross_similarity", "cross_similarity", "sem_recycling"] + [m + "_dm" for m in metrics]].to_dict(orient="records"),
        "semantic_effects": pd.DataFrame(drow).to_dict(orient="records"),
    }, default=float))
    pd.set_option("display.width", 220)
    print(tl[["move", "n_with", "b_after", "p_after", "b_before", "p_before"]].round(3))
    print(pd.DataFrame(brows).round(3))
    print(cyc.pivot(index="cycle", columns="condition", values="meanD").round(1))
    print(sw.round(3))
    print(pd.DataFrame(drow).round(3))
    print(ge.round(3))
    print("\nPart F1 Toward vs Away (conf + extremity adjusted):\n", f1_df.round(4))
    print("\nPart F2 Wrong-counter (conf + extremity adjusted):\n", f2_df.round(4))
    print(f"  conf_T0 median fol={NUM['conf:wc:conf:medfol']} held={NUM['conf:wc:conf:medheld']} p={u_conf.pvalue:.4f}; |T0| median fol={NUM['conf:wc:ext:medfol']} held={NUM['conf:wc:ext:medheld']} p={u_ext.pvalue:.4f}")
    print("\nPart F3 Turn-level (conf + extremity [+ room] adjusted):\n", f3_df.round(4))
    print("\nPart F4 Descriptive:\n", {k: v for k, v in NUM.items() if k.startswith("conf:rho") or k.startswith("conf:mean")})


if __name__ == "__main__":
    main()

"""Person or situation? Cross-task consistency within participants. Run after 09 and 08b.

Every participant did both tasks under the same agreement structure, so for each participant we can ask
whether what happened in one task recurred in the other. Consistency is tested within condition
(Mantel-Haenszel across the three structures), because a code that depends on the structure would
otherwise look consistent across tasks for that reason alone.

Outputs: outputs/analysis/person_consistency_codes.csv, outputs/analysis/person_numbers.json
(merged into numbers.tex by 10_export_tex.py with the prefix "person:").
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import cohen_kappa_score
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "outputs/analysis"
s = pd.read_csv(A / "session_table.csv")
assert len(s) == 254
cond = s.drop_duplicates("participant_no").set_index("participant_no").condition
NUM: dict[str, str] = {}


def fp(p: float) -> str:
    return "$<$\\,.001" if p < 0.001 else f"$=$\\,{p:.3f}".replace("0.", ".", 1)


def r2(x: float) -> str:
    return f"{x:.2f}".replace("0.", ".", 1).replace("-", r"\ensuremath{-}")


def wide(col: str) -> pd.DataFrame:
    w = s.pivot(index="participant_no", columns="task_type", values=col)
    assert len(w) == 127 and w.notna().all().all()
    return w.join(cond)


# --- 1. Trajectory: does the same person take the same path in both tasks? -----------------------
w = wide("trajectory")
NUM["trajKappa"] = f"{cohen_kappa_score(w.normative, w.informative):.2f}".replace("0.", ".", 1)
NUM["trajSame"] = str(int((w.normative == w.informative).sum()))
chi = stats.chi2_contingency(pd.crosstab(w.normative, w.informative))
NUM["trajChiP"] = fp(chi[1])
# expected agreement if the two tasks were independent, given the margins
pn, pi = w.normative.value_counts(normalize=True), w.informative.value_counts(normalize=True)
NUM["trajSameExp"] = f"{127 * sum(pn.get(k, 0) * pi.get(k, 0) for k in pn.index):.0f}"
wn = wide("net_toward")
rho = stats.spearmanr(wn.normative, wn.informative)
NUM["netRho"] = r2(rho.statistic).replace(r"\ensuremath{-}.00", ".00")
NUM["netRhoP"] = fp(rho.pvalue)
# same question within each structure
for c in ["Majority", "Minority", "Diffusion"]:
    d = wn[wn.condition == c]
    NUM[f"netRho{c}"] = r2(stats.spearmanr(d.normative, d.informative).statistic)

# --- 2. Codes: which reflection codes and chat moves recur in the same person? --------------------
FAMILY = {c: "reflection" for c in ["PRIOR", "CONTENT", "CONSENSUS", "VERIFY", "REPETITIVE", "UNRESPONSIVE", "WEAK",
                                    "AGENDA", "CREDIBLE", "DISSENT_VALUE", "SWITCH_DOUBT", "SWITCH_OPEN", "UNMOVED",
                                    "MOVED", "STRENGTHENED", "REFLECTION", "PRESSURE", "NEGATIVE", "POSITIVE",
                                    "CONFUSED", "STARTED_UNSURE", "GAP"]}
FAMILY.update({c: "moves" for c in s.columns if c.startswith("any_")})
rows = []
for code, fam in FAMILY.items():
    if code not in s.columns:
        continue
    w = wide(code)
    nn, ni = int(w.normative.sum()), int(w.informative.sum())
    if min(nn, ni) < 8 or max(nn, ni) > 127 - 8:   # too sparse or near-universal to test
        continue
    tabs = [pd.crosstab(g.normative, g.informative).reindex(index=[0, 1], columns=[0, 1], fill_value=0).values
            for _, g in w.groupby("condition")]
    st = StratifiedTable(tabs)
    both = int(((w.normative == 1) & (w.informative == 1)).sum())
    rows.append(dict(code=code, family=fam, n_norm=nn, n_inf=ni, n_both=both,
                     or_mh=st.oddsratio_pooled, p=st.test_null_odds(correction=True).pvalue))
r = pd.DataFrame(rows)
r["p_bh"] = multipletests(r.p, method="fdr_bh")[1]
r = r.sort_values("p")
r.to_csv(A / "person_consistency_codes.csv", index=False)
NUM["codesTested"] = str(len(r))
NUM["codesSig"] = str(int((r.p_bh < 0.05).sum()))
for _, x in r.iterrows():
    k = x.code.replace("any_", "")
    NUM[f"{k}:or"] = f"{x.or_mh:.1f}"
    NUM[f"{k}:pbh"] = fp(x.p_bh)
    NUM[f"{k}:both"] = str(x.n_both)

# --- 3. Were the agents themselves more alike across one person's two sessions? -------------------
# Agents were generated independently per session; if their measured behaviour did not recur across a
# person's two sessions, a recurring complaint cannot be explained by recurring agent behaviour.
ag = pd.read_csv(ROOT / "data/agent_features_semantic.csv")
for m in ["sem_self_repetition", "sem_cross_similarity", "sem_responsiveness"]:
    x = ag.pivot(index="participant_no", columns="task_type", values=m).join(cond)
    # demean within condition x task so structure-level differences do not create a correlation
    for t in ["normative", "informative"]:
        x[t] = x[t] - x.groupby("condition")[t].transform("mean")
    rr = stats.spearmanr(x.normative, x.informative)
    NUM[f"agentRho:{m}"] = r2(rr.statistic)
    NUM[f"agentRhoP:{m}"] = fp(rr.pvalue)

# --- 3b. Does an appraisal recur even when the agents' measured behaviour in the second task is held fixed?
# Chronological logistic model (n = 127 participants): predict second-task appraisal from first-task
# appraisal, adjusting for the second task's demeaned/standardised agent measures, condition and task type.
pairs = {"REPETITIVE": ["sem_self_repetition", "sem_cross_similarity"], "UNRESPONSIVE": ["sem_responsiveness"]}
agm = ag.merge(s[["participant_no", "task_type", "task_position"] + list(pairs)],
               on=["participant_no", "task_type"], validate="1:1")
first = agm[agm.task_position == 1].set_index("participant_no").sort_index()
second = agm[agm.task_position == 2].set_index("participant_no").sort_index()
assert len(first) == 127 and len(second) == 127 and (first.index == second.index).all()
for code, ms in pairs.items():
    d = second.copy()
    d["first_code"] = first[code]
    for m in ms:
        d[m] = (d[m] - d.groupby(["condition", "task_type"])[m].transform("mean")) / d[m].std()
    f = f"{code} ~ first_code + " + " + ".join(ms) + " + C(condition) + C(task_type)"
    fit = smf.logit(f, d).fit(disp=False)
    assert fit.mle_retvals["converged"] and fit.nobs == 127
    NUM[f"adj:{code}:or"] = f"{np.exp(fit.params['first_code']):.1f}"
    NUM[f"adj:{code}:p"] = fp(fit.pvalues["first_code"])
    for m in ms:
        NUM[f"adj:{code}:{m}:p"] = fp(fit.pvalues[m])

# --- 4. Task order (robustness): did the second task go differently? --------------------------------
s["second"] = (s.task_position == 2).astype(int)
g = smf.gee("net_toward ~ second + C(task_type) + C(condition)", "participant_no", s,
            cov_struct=sm.cov_struct.Exchangeable()).fit()
NUM["orderB"] = f"{g.params['second']:.1f}".replace("-", r"\ensuremath{-}")
NUM["orderP"] = fp(g.pvalues["second"])
s["toward"] = (s.trajectory == "Toward").astype(int)
g = smf.gee("toward ~ second + C(task_type) + C(condition)", "participant_no", s,
            cov_struct=sm.cov_struct.Exchangeable(), family=sm.families.Binomial()).fit()
NUM["orderTowardOR"] = f"{np.exp(g.params['second']):.2f}"
NUM["orderTowardP"] = fp(g.pvalues["second"])

(A / "person_numbers.json").write_text(json.dumps({"person:" + k: v for k, v in NUM.items()}, indent=1))
print(r.round(4).to_string(index=False))
print(json.dumps(NUM, indent=1))

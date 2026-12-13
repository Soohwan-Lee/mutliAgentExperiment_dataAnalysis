"""Post-hoc checks of timing, self-reports and factual endpoints. Run after 09."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "outputs/analysis"
s = pd.read_csv(A / "session_table.csv")
key = ["participant_no", "task_type"]
assert len(s) == 254 and not s.duplicated(key).any()
out = {}


def fp(p: float) -> str:
    return "< .001" if p < 0.001 else f"{p:.3f}".lstrip("0")


def count(name, mask):
    out[name] = int(mask.sum())


# Q2 does not specify direction. Compare both sources using identical endpoints.
for name, mask in {"chat": s.any_SHIFT.eq(1), "report": s.account.eq("reports change"),
                   "unchanged": s.account.eq("reports no change")}.items():
    d = s[mask]
    out[name] = len(d)
    for band in [5, 10, 15]:
        count(f"{name}Away{band}", d.net_toward <= -band)
        count(f"{name}Toward{band}", d.net_toward >= band)
        count(f"{name}Either{band}", d.net_toward.abs() >= band)
count("overlap", s.any_SHIFT.eq(1) & s.account.eq("reports change"))

# Final polarity relative to the assigned position, including neutral starts and ends.
i = s[s.task_type.eq("informative")].copy()
assert len(i) == i.participant_no.nunique() == 127 and i.counter_position_correct.notna().all()
i["wrong"] = i.counter_position_correct.eq(False).astype(int)
i["follow"] = i.net_toward.ge(10).astype(int)
w = i[i.wrong.eq(1)]
end = w.op_T4 * w.counter_dir
f = w.follow.eq(1)
count("wrongEnd", f & end.gt(0))
count("rightEnd", f & end.lt(0))
count("neutralEnd", f & end.eq(0))
count("reversed", f & end.gt(0) & w.op_T0.ne(0))
count("neutralStart", f & end.gt(0) & w.op_T0.eq(0))
count("otherWrong", ~f & end.gt(0))
count("askVerify", w.any_ASK.eq(1) & w.VERIFY.eq(1))
for name, extra in [("raw", ""), ("adjusted", " + conf_T0 + abs(op_T0)")]:
    fit = smf.logit("follow ~ any_ASK * wrong" + extra, i).fit(disp=False)
    assert fit.mle_retvals["converged"] and fit.nobs == len(i)
    term = "any_ASK:wrong"
    for suffix, val in zip(["OR", "Lo", "Hi"], [fit.params[term], *fit.conf_int().loc[term]]):
        out[name + suffix] = f"{np.exp(val):.2f}"
    out[name + "P"] = fp(float(fit.pvalues[term]))

# Contrasting non-validation cases on the same statement.
for uid in ["R007I", "R067I"]:
    case = w.loc[w.unit_id.eq(uid)].squeeze()
    assert case.split != "val" and case.condition == "Majority" and case.topic_index == 0
    for k in range(5):
        out[f"{uid}T{k}"] = int(case[f"op_T{k}"])

# Compare preceding vs following updates on exactly the same turns.
t = pd.read_csv(ROOT / "data/turns.csv").merge(
    pd.read_csv(ROOT / "outputs/labels_turns.csv"), on="unit_id", validate="1:1")
t = t[t.cycle >= 2].merge(s[key + [f"op_T{k}" for k in range(5)]], on=key, validate="m:1")
assert len(t) == 761
t["contrast"] = [r.counter_dir * (2*r[f"op_T{r.cycle-1}"] - r[f"op_T{r.cycle-2}"] - r[f"op_T{r.cycle}"])
                 for _, r in t.iterrows()]
moves = ["REBUT", "SHIFT", "AGREE"]
ps = []
for move in moves:
    fit = smf.gee(f"contrast ~ {move} + C(task_type) + C(cycle)", groups="participant_no",
                  data=t, cov_struct=sm.cov_struct.Exchangeable()).fit()
    assert fit.converged
    for suffix, val in zip(["B", "Lo", "Hi"], [fit.params[move], *fit.conf_int().loc[move]]):
        out[move + suffix] = f"{val:.1f}"
    ps.append(fit.pvalues[move])
for move, p in zip(moves, multipletests(ps, method="fdr_bh")[1]):
    out[move + "Q"] = fp(float(p))

(A / "contrasts.json").write_text(json.dumps(out, indent=2) + "\n")
print(out)

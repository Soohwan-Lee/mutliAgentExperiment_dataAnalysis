"""Export every number and table the manuscript uses, so that no result is typed by hand.

Writes to outputs/tex/:
  numbers.tex                    \\val{key} lookups (percentages are integers without the % sign)
  tab_codebook_turns.tex         appendix codebook tables (from the frozen codebook JSON)
  tab_codebook_reflections.tex
  tab_reliability_turns.tex      LLM run-to-run and cross-model agreement; human columns pending
  tab_reliability_reflections.tex
and, with --paper PATH, copies them into PATH/sections/generated/.

Run from qualitative/ after 05_aggregate.py (both codebooks), 07_validation_stats.py (optional) and 09_analysis.py.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
A = OUT / "analysis"
TEX = OUT / "tex"
TEX.mkdir(parents=True, exist_ok=True)

lines: list[str] = []


def put(key: str, value) -> None:
    if isinstance(value, float):
        value = f"{value:.2f}"
    lines.append(f"\\expandafter\\def\\csname v@{key}\\endcsname{{{value}}}")


def pct(x: float) -> int:
    # Half-up rounding so LaTeX integers match JS Math.round(100 * x) in all figures.
    return int(math.floor(100 * float(x) + 0.5 + 1e-12))


def fmt_or(x: float) -> str:
    if pd.isna(x):
        return "--"
    return f"{x:.1f}" if x < 100 else "$>$\\,100"


def esc(s: str) -> str:
    rep = {"&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "’": "'", "‘": "`", "“": "``", "”": "''", "—": "---", "–": "--"}
    return "".join(rep.get(c, c) for c in str(s))


def numbers() -> None:
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    turns = pd.read_csv(HERE / "data" / "turns.csv")
    put("nSessions", len(s)); put("nParticipants", s.participant_no.nunique())
    put("nTurns", f"{len(turns):,}".replace(",", "{,}"))
    put("nReflections", len(pd.read_csv(HERE / "data" / "reflections.csv")))
    for g in ["Away", "Toward", "Mixed"]:
        put(f"trajall:{g}", int((s.trajectory == g).sum()))
        put(f"trajallpct:{g}", pct((s.trajectory == g).mean()))
        for t in ["normative", "informative"]:
            put(f"trajtask:{t}:{g}", int(((s.trajectory == g) & (s.task_type == t)).sum()))
        for c in s.condition.unique():
            for t in ["normative", "informative"]:
                put(f"traj:{c}:{t}:{g}", int(((s.trajectory == g) & (s.condition == c) & (s.task_type == t)).sum()))
    for d, n in s.trajectory_detail.value_counts().items():
        put(f"trajdetail:{d}", int(n))
    put("nTzero", int((s.op_T0 == 0).sum()))
    for sp, n in s.split.value_counts().items():
        put(f"split:{sp}", int(n))
    turns_with_split = turns.merge(s[["participant_no", "task_type", "split"]], on=["participant_no", "task_type"])
    for sp, n in turns_with_split.split.value_counts().items():
        put(f"split:{sp}:turns", int(n))
    inf = s[s.task_type == "informative"]
    put("nInfSessions", len(inf))
    put("nInfWrongCounter", int((~inf.counter_position_correct.astype(bool)).sum()))
    put("nInfRightCounter", int(inf.counter_position_correct.astype(bool).sum()))
    tz = json.loads((A / "inf_tzero_summary.json").read_text())
    put("nInfTzero", tz["n_inf_tzero"])
    put("nInfWrongTzero", tz["n_wrong_tzero"])
    put("nInfWrongTzeroFol", tz["n_wrong_tzero_followed"])
    put("nInfRightTzero", tz["n_right_tzero"])

    # Prevalence tables.
    sess = pd.read_csv(A / "session_table.csv")
    lt = pd.read_csv(OUT / "labels_turns.csv", index_col=0)
    tt = turns.merge(lt, left_on="unit_id", right_index=True)
    tt["ADDRESS"] = tt.text.fillna("").str.contains(r"\bagent\s*[123]\b|\bA[123]\b", case=False, regex=True).astype(int)
    tcodes = list(lt.columns) + ["ADDRESS"]
    for c in tcodes:
        put(f"turnall:{c}", pct(tt[c].mean())); put(f"turnn:{c}", int(tt[c].sum()))
        put(f"sessany:{c}", pct(sess[f"any_{c}"].mean()))
        for t, d in tt.groupby("task_type"):
            put(f"turntask:{c}:{t}", pct(d[c].mean()))
        for k, d in tt.groupby("condition"):
            put(f"turncond:{c}:{k}", pct(d[c].mean()))
        for (k, t), d in tt.groupby(["condition", "task_type"]):
            put(f"turnprev:{c}:{k}:{t}", pct(d[c].mean()))
        for k, d in tt.groupby("cycle"):
            put(f"turncycle:{c}:{k}", pct(d[c].mean()))
        for g, d in sess.groupby("trajectory"):
            put(f"movetraj:{c}:{g}", pct(d[f"any_{c}"].mean()))
    rcodes = list(pd.read_csv(OUT / "labels_reflections.csv", index_col=0).columns)
    for c in rcodes:
        put(f"reflall:{c}", pct(sess[c].mean())); put(f"refln:{c}", int(sess[c].sum()))
        for t, d in sess.groupby("task_type"):
            put(f"refltask:{c}:{t}", pct(d[c].mean()))
        for k, d in sess.groupby("condition"):
            put(f"reflcond:{c}:{k}", pct(d[c].mean()))
        for (k, t), d in sess.groupby(["condition", "task_type"]):
            put(f"reflprev:{c}:{k}:{t}", pct(d[c].mean())); put(f"refln:{c}:{k}:{t}", int(d[c].sum()))
        for g, d in sess.groupby("trajectory"):
            put(f"refltraj:{c}:{g}", pct(d[c].mean())); put(f"reflntraj:{c}:{g}", int(d[c].sum()))
    for g, d in sess.groupby("trajectory"):
        put(f"ntraj:{g}", len(d))
    for (t, g), d in sess.groupby(["task_type", "trajectory"]):
        put(f"ntrajtask:{t}:{g}", len(d))
        for c in tcodes:
            put(f"movetrajtask:{c}:{t}:{g}", pct(d[f"any_{c}"].mean()))
            put(f"movetrajtaskn:{c}:{t}:{g}", int(d[f"any_{c}"].sum()))
        for c in rcodes:
            put(f"refltrajtask:{c}:{t}:{g}", pct(d[c].mean()))
            put(f"refltrajtaskn:{c}:{t}:{g}", int(d[c].sum()))

    # Tests Toward vs Away (pooled Fisher and task-stratified CMH).
    tests = pd.read_csv(A / "tests_toward_vs_away.csv")
    for _, r in tests.iterrows():
        k = r.code.replace("any_", "")
        fam = "move" if r.family.startswith("moves") else "refl"
        put(f"test:{fam}:{k}:or", fmt_or(r.odds_ratio))
        put(f"test:{fam}:{k}:p", fmt_p(r.p_bh))
        if "cmh_or" in r:
            put(f"cmh:{fam}:{k}:or", fmt_or(r.cmh_or))
            put(f"cmh:{fam}:{k}:p", fmt_p(r.cmh_p_bh))
            put(f"cmhraw:{fam}:{k}:p", fmt_p(r.cmh_p))

    tbt = pd.read_csv(A / "tests_toward_vs_away_by_task.csv")
    for _, r in tbt.iterrows():
        k = r.code.replace("any_", "")
        fam = "move" if r.family.startswith("moves") else "refl"
        put(f"tasktest:{fam}:{k}:{r.task}:or", fmt_or(r.odds_ratio))
        put(f"tasktest:{fam}:{k}:{r.task}:p", fmt_p(r.p))
        put(f"tasktest:{fam}:{k}:{r.task}:pbh", fmt_p(r.p_bh))

    # Say-do.
    sd = json.loads((A / "saydo_summary.json").read_text())
    for k, v in sd.items():
        if k == "pct_no_change_moved_away":
            put(f"saydo:{k}", pct(v))
        else:
            put(f"saydo:{k}", v if not isinstance(v, float) else f"{v:.0f}")
    ct = pd.read_csv(A / "saydo_crosstab.csv", index_col=0)
    for a in ct.index:
        for b in ct.columns:
            put(f"saydoct:{a}:{b}", int(ct.loc[a, b]))
        put(f"saydorow:{a}", int(ct.loc[a].sum()))

    # Case displacements for quoted sessions (never hand-type numbers).
    for _, r in sess.iterrows():
        put(f"case:{r.unit_id}:toward", int(round(r.net_toward)))
        put(f"case:{r.unit_id}:away", int(round(-r.net_toward)))
        put(f"case:{r.unit_id}:T0", int(r.op_T0))
        put(f"case:{r.unit_id}:T4", int(r.op_T4))

    # Informational correctness.
    ic = pd.read_csv(A / "informative_correctness_behaviour.csv", index_col=0)
    for a in ic.index:
        key = "right" if "correct answer" in a and "incorrect" not in a else "wrong"
        for b in ic.columns:
            put(f"inf:{key}:{b}", int(ic.loc[a, b]))
            put(f"infpct:{key}:{b}", pct(ic.loc[a, b] / ic.loc[a].sum()))
    icc = pd.read_csv(A / "informative_correctness_codes.csv", index_col=0)
    for a in icc.index:
        key = "right" if "incorrect" not in a else "wrong"
        for c in icc.columns:
            put(f"infcode:{key}:{c.replace('any_', '')}", pct(icc.loc[a, c]))
    wm = pd.read_csv(A / "informative_wrong_counter_by_movement.csv", index_col=0)
    for a in wm.index:
        key = "toward" if str(a) == "True" else "nottoward"
        for c in wm.columns:
            put(f"wrongmove:{key}:{c.replace('any_', '')}", pct(wm.loc[a, c]))

    wt = pd.read_csv(A / "tests_wrong_counter_followed.csv")
    for _, r in wt.iterrows():
        k = r.code.replace("any_", "")
        put(f"wtest:{k}:or", fmt_or(r.odds_ratio)); put(f"wtest:{k}:p", fmt_p(r.p_bh))
        put(f"wtest:{k}:praw", fmt_p(r.p))
        put(f"wtest:{k}:n1", int(r.n1)); put(f"wtest:{k}:n2", int(r.n2))
    put("wtest:N1", int(wt.N1.iloc[0])); put("wtest:N2", int(wt.N2.iloc[0]))

    rt = pd.read_csv(A / "tests_right_counter_followed.csv")
    for _, r in rt.iterrows():
        k = r.code.replace("any_", "")
        put(f"rtest:{k}:n1", int(r.n1)); put(f"rtest:{k}:N1", int(r.N1))
        put(f"rtest:{k}:n2", int(r.n2)); put(f"rtest:{k}:N2", int(r.N2))
        put(f"rtest:{k}:pct1", pct(r.n1 / r.N1)); put(f"rtest:{k}:pct2", pct(r.n2 / r.N2))
        put(f"rtest:{k}:or", fmt_or(r.odds_ratio)); put(f"rtest:{k}:p", fmt_p(r.p)); put(f"rtest:{k}:pbh", fmt_p(r.p_bh))

    for prefix, fname in [
        ("robust", "robust_wrong_counter_no_cohesion.csv"),
        ("robust2", "robust_wrong_counter_no_ambiguous.csv"),
        ("robustnz", "robust_wrong_counter_no_tzero.csv"),
    ]:
        rb = pd.read_csv(A / fname)
        for _, r in rb.iterrows():
            k = r.code.replace("any_", "")
            for f in ["n1", "N1", "n2", "N2"]:
                put(f"{prefix}:{k}:{f}", int(r[f]))
            if k != "N":
                put(f"{prefix}:{k}:or", fmt_or(r.odds_ratio))
                put(f"{prefix}:{k}:p", fmt_p(r.p))
                put(f"{prefix}:{k}:pbh", fmt_p(r.p_bh))

    for k, v in json.loads((A / "wrong_counter_ask_not_unsure.json").read_text()).items():
        put(f"asknotunsure:{k}", v)

    devex = pd.read_csv(A / "dev_excluded_check.csv")
    for _, r in devex.iterrows():
        k = r.code.replace("any_", "")
        fam = "move" if r.family.startswith("moves") else ("refl" if r.family.startswith("reflection") else "wrong")
        if "cmh_p_bh" in r and pd.notna(r.cmh_p_bh):
            put(f"devex:{fam}:{k}:or", fmt_or(r.cmh_or))
            put(f"devex:{fam}:{k}:p", fmt_p(r.cmh_p_bh))
        else:
            put(f"devex:{fam}:{k}:or", fmt_or(r.odds_ratio))
            put(f"devex:{fam}:{k}:p", fmt_p(r.p))

    cc = json.loads((A / "corpus_checks.json").read_text())
    put("c1:CONCEDE:n", cc["c1_CONCEDE_n"])
    put("c1:PROBE:n", cc["c1_PROBE_n"])
    put("c1:SCOPE:n", cc["c1_SCOPE_n"])
    put("nMissingTurnSessions", cc["n_sessions_not_4_turns"])

    # Agent-side features.
    fc = pd.read_csv(A / "agent_features_by_condition.csv", index_col=[0, 1])
    for (k, t), r in fc.iterrows():
        for m in fc.columns:
            put(f"feat:{k}:{t}:{m}", f"{r[m]:.2f}")
    fr = pd.read_csv(A / "agent_features_vs_appraisal.csv")
    for _, r in fr.iterrows():
        put(f"featrep:{r.code}:{r.metric}:r", f"{r.rank_biserial:.2f}")
        put(f"featrep:{r.code}:{r.metric}:p", fmt_p(r.p_bh))
        put(f"featrep:{r.code}:{r.metric}:myes", f"{r.median_yes:.2f}")
        put(f"featrep:{r.code}:{r.metric}:mno", f"{r.median_no:.2f}")

    # Reliability summaries.
    for cb in ["turns", "reflections"]:
        rel = pd.read_csv(OUT / f"reliability_runs_{cb}.csv")
        if "alpha_runs" not in rel:  # single run: no run-to-run agreement yet
            rel["alpha_runs"] = float("nan"); rel["pct_units_unanimous"] = float("nan")
        put(f"rel:{cb}:alphamin", f"{rel.alpha_runs.min():.2f}")
        put(f"rel:{cb}:alphamed", f"{rel.alpha_runs.median():.2f}")
        put(f"rel:{cb}:nalpha80", int((rel.alpha_runs >= 0.80).sum()))
        put(f"rel:{cb}:ncodes", len(rel))
        put(f"rel:{cb}:unanimous", pct((rel.pct_units_unanimous * rel.n_units).sum() / rel.n_units.sum()))
        if "kappa_vs_second_model" in rel:
            put(f"rel:{cb}:k2med", f"{rel.kappa_vs_second_model.median():.2f}")
            put(f"rel:{cb}:k2min", f"{rel.kappa_vs_second_model.min():.2f}")
            put(f"rel:{cb}:k2max", f"{rel.kappa_vs_second_model.max():.2f}")
            put(f"rel:{cb}:nk2sixty", int((rel.kappa_vs_second_model >= 0.60).sum()))
        for _, r in rel.iterrows():
            put(f"alpha:{cb}:{r.code}", f"{r.alpha_runs:.2f}")
        vf = OUT / f"verbatim_{cb}.json"
        if vf.exists():
            v = json.loads(vf.read_text())
            put(f"rel:{cb}:verbatim", f"{100 * v['rate']:.1f}"); put(f"rel:{cb}:nspans", v["n"])
        val = OUT / f"validation_{cb}.csv"
        put(f"human:{cb}", "available" if val.exists() else "pending")

    # Numbers from 13_process_analysis.py (already formatted as strings).
    pf = A / "process_numbers.json"
    if pf.exists():
        for k, v in json.loads(pf.read_text()).items():
            put(k, v)

    # Numbers from 15_person_situation.py (keys already prefixed "person:").
    pn = A / "person_numbers.json"
    if pn.exists():
        for k, v in json.loads(pn.read_text()).items():
            put(k, v)

    for key, value in json.loads((A / "contrasts.json").read_text()).items():
        put("check:" + key, value)

    (TEX / "numbers.tex").write_text(
        "% Generated by qualitative/src/10_export_tex.py. Do not edit by hand.\n"
        "\\makeatletter\n\\newcommand{\\val}[1]{\\@ifundefined{v@#1}{\\textcolor{red}{\\textbf{??#1}}}{\\csname v@#1\\endcsname}}\n"
        + "\n".join(l.replace("v@", "v@") for l in lines) + "\n\\makeatother\n")


def fmt_p(p: float) -> str:
    # includes the relation sign, so the text writes $p$\,\val{...}
    if p < 0.001:
        return "$<$\\,.001"
    return "$=$\\," + f"{p:.3f}".lstrip("0")


def codebook_tables() -> None:
    for cb in ["turns", "reflections"]:
        book = json.loads((HERE / "codebook" / f"codebook_{cb}.json").read_text())
        rows = []
        group = None
        for c in book["codes"]:
            g = c.get("group")
            if g and g != group:
                gl = book["groups"][g] if isinstance(book.get("groups"), dict) and g in book["groups"] else g
                gl = gl["label"] if isinstance(gl, dict) else gl
                rows.append(f"\\multicolumn{{3}}{{l}}{{\\textit{{{esc(str(gl).capitalize())}}}}}\\\\")
                group = g
            ex = c["examples"][0] if c.get("examples") else ""
            rows.append(f"\\code{{{esc(c['id'])}}} & {esc(c['label'])}. {esc(c['definition'])} & ``{esc(ex)}''\\\\")
        body = "\n".join(rows)
        (TEX / f"tab_codebook_{cb}.tex").write_text(
            "% Generated by qualitative/src/10_export_tex.py from codebook/codebook_" + cb + f".json (v{book['version']}).\n"
            "{\\small\n\\begin{longtable}{@{}p{0.23\\linewidth}p{0.43\\linewidth}p{0.28\\linewidth}@{}}\n"
            "\\toprule Code & Definition & Example (development split, verbatim)\\\\ \\midrule\n\\endhead\n"
            f"{body}\n\\bottomrule\n\\end{{longtable}}\n}}\n")


def reliability_tables() -> None:
    for cb in ["turns", "reflections"]:
        rel = pd.read_csv(OUT / f"reliability_runs_{cb}.csv")
        if "alpha_runs" not in rel:
            rel["alpha_runs"] = float("nan")
        val_path = OUT / f"validation_{cb}.csv"
        val = pd.read_csv(val_path).set_index("code") if val_path.exists() else None
        rows = []
        for _, r in rel.iterrows():
            k2 = f"{r.kappa_vs_second_model:.2f}" if "kappa_vs_second_model" in rel and pd.notna(r.kappa_vs_second_model) else "--"
            if val is not None and r.code in val.index:
                hk = f"{val.loc[r.code, 'kappa']:.2f}" if pd.notna(val.loc[r.code, "kappa"]) else "--"
            else:
                hk = "pending"
            rows.append(f"\\code{{{esc(r.code)}}} & {int(r.n_positive)} & {100 * r.prevalence:.0f} & {r.alpha_runs:.2f} & {k2} & {hk}\\\\")
        (TEX / f"tab_reliability_{cb}.tex").write_text(
            "% Generated by qualitative/src/10_export_tex.py.\n"
            "{\\small\n\\begin{longtable}{@{}lrrrrr@{}}\n\\toprule\n"
            "Code & $n$ & \\% units & $\\alpha$ (3 runs) & $\\kappa$ (2nd model) & $\\kappa$ (human)\\\\ \\midrule\n\\endhead\n"
            + "\n".join(rows) + "\n\\bottomrule\n\\end{longtable}\n}\n")


def conf_table() -> None:
    ge = pd.read_csv(A / "process_gee_toward_away.csv").set_index("code")
    wt = pd.read_csv(A / "tests_wrong_counter_followed.csv").set_index("code")
    tl = pd.read_csv(A / "process_turn_level.csv").set_index("move")
    f1_df = pd.read_csv(A / "process_conf_toward_away.csv")
    f2_df = pd.read_csv(A / "process_conf_wrong_counter.csv")
    f3_df = pd.read_csv(A / "process_conf_turn_level.csv")

    rows = ["\\multicolumn{4}{@{}l}{\\textit{Toward vs.\\ Away sessions (GEE logistic OR; cov.: task, conf.\\ $T_0$, $|T_0|$)}}\\\\"]
    for _, r in f1_df.iterrows():
        u = ge.loc[r.code]
        lbl = f"\\code{{{esc(r.code.replace('any_', ''))}}}" + (" (turn)" if r.code.startswith("any_") else " (refl.)")
        rows.append(f"{lbl} & OR {fmt_or(u.or_)} ({fmt_p(u.p_bh)}) & OR {fmt_or(r.or_)} & {fmt_p(r.p_bh)}\\\\")

    rows.append("\\midrule\n\\multicolumn{4}{@{}l}{\\textit{Wrong-counter followers vs.\\ hold-outs (logit OR; cov.: conf.\\ $T_0$, $|T_0|$)}}\\\\")
    for _, r in f2_df.iterrows():
        u = wt.loc[r.code]
        lbl = f"\\code{{{esc(r.code.replace('any_', ''))}}}" + (" (turn)" if r.code.startswith("any_") else " (refl.)")
        rows.append(f"{lbl} & OR {fmt_or(u.odds_ratio)} ({fmt_p(u.p_bh)}) & OR {fmt_or(r.or_)} & {fmt_p(r.p_bh)}\\\\")

    rows.append("\\midrule\n\\multicolumn{4}{@{}l}{\\textit{Turn-level updates (GEE $\\beta$; cov.: task, cycle, conf.\\ $T_0$, $|T_0|$ [+ room for after])}}\\\\")
    for _, r in f3_df.iterrows():
        u = tl.loc[r.move]
        ub = u[f"b_{r.direction}"]
        up = u[f"p_{r.direction}"]
        lbl = f"\\code{{{esc(r.move)}}} ({r.direction})"
        rows.append(f"{lbl} & $\\beta = {ub:+.1f}$ ({fmt_p(up)}) & $\\beta = {r.b:+.1f}$ & {fmt_p(r.p)}\\\\")

    (TEX / "tab_robust_confidence.tex").write_text(
        "% Generated by qualitative/src/10_export_tex.py.\n"
        "{\\small\n\\begin{longtable}{@{}lrrr@{}}\n\\toprule\n"
        "Contrast & Unadjusted ($p_{\\mathrm{BH}}$ / raw $p$) & Adjusted & Adjusted $p_{\\mathrm{BH}}$ / $p$\\\\ \\midrule\n\\endhead\n"
        + "\n".join(rows).replace("$-$", "-") + "\n\\bottomrule\n\\end{longtable}\n}\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", type=Path, help="paper repository root; copies outputs to sections/generated/")
    args = ap.parse_args()
    numbers(); codebook_tables(); reliability_tables(); conf_table()
    if args.paper:
        dst = args.paper / "sections" / "generated"
        dst.mkdir(parents=True, exist_ok=True)
        for f in TEX.glob("*.tex"):
            shutil.copy(f, dst / f.name)
        print("copied to", dst)
    print("wrote", sorted(p.name for p in TEX.glob("*.tex")))


if __name__ == "__main__":
    main()

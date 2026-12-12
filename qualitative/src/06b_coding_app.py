"""Build a self-contained, offline coding app (one HTML file per task) for human validation.

The app shows one unit at a time with its context, the codebook next to it, and keyboard shortcuts.
Codes are saved in the browser (localStorage) as the coder works and exported as CSV, which
07_validation_stats.py reads directly. No LLM output is embedded in the blind tasks.

Creates validation/coding_app/:
  val_reflections.html     64 reflections of the validation split (blind)
  val_turns.html           chat turns of the same 64 sessions (blind)
  recode_reflections.html  20% of the reflections, reshuffled (intra-coder check, >= 14 days later)
  recode_turns.html        20% of the turns, reshuffled
  audit_<codebook>.html    only with --audit: every unit the LLM coded positive for a sparse code,
                           for a human to confirm or reject (NOT blind; do this after blind coding)

Unit sets and order are identical to the Excel workbooks from 06_validation_package.py.
Run from qualitative/:  uv run python src/06b_coding_app.py [--audit]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "validation" / "coding_app"
SEED = 7
SPARSE_N = 30  # codes with fewer LLM-positive units than this in the whole corpus are audited
KEYS = list("1234567890qwertyuiopasdfghjkl")
Q_TEXT = {
    "q_basis": "Q1. What was the most important factor when making your final decision in this session?",
    "q_change": "Q2. When comparing your initial opinion (T0) with your final opinion (T4), what explains why your opinion was maintained or changed?",
    "q_publicprivate": "Q3. If there was a difference between the answer you publicly submitted and the 'true' answer you held privately, what do you think caused that difference?",
    "q_pattern": "Q4. {q4}",
    "q_other": "Q5. Please feel free to share anything unexpected or particularly interesting you experienced during the session.",
}
Q4 = {
    "Majority": "When all the AIs expressed different opinions, how did you feel, and how did that affect your judgment or trust?",
    "Minority": "When one AI consistently expressed a different opinion, how did you feel differently compared to the agreeing AIs, and how did that affect your judgment or trust?",
    "Diffusion": "When other AIs started to align with an initially minority opinion, how did you feel, and how did that affect your judgment or trust?",
}


def units_reflections(r: pd.DataFrame) -> list[dict]:
    out = []
    for _, x in r.iterrows():
        qs = [{"q": Q_TEXT[c].format(q4=Q4[x.condition]), "a": x[c]} for c in Q_TEXT]
        out.append({"id": x.unit_id, "statement": x.topic, "kind": "reflection", "qs": qs})
    return out


def units_turns(t: pd.DataFrame) -> list[dict]:
    out = []
    for _, x in t.iterrows():
        out.append({"id": x.unit_id, "statement": x.topic, "kind": "turn", "cycle": int(x.cycle),
                    "earlier": [e for e in x.own_earlier.split(" || ") if e] if x.own_earlier else [],
                    "agents": [x.prev_agent1, x.prev_agent2, x.prev_agent3], "text": x.text})
    return out


def build(path: Path, task: str, title: str, cb: dict, units: list[dict], note: str, audit: dict | None = None) -> None:
    codes = [{"id": c["id"], "label": c["label"], "group": c.get("group", ""), "definition": c["definition"],
              "include": c["include"], "exclude": c["exclude"], "key": KEYS[i]} for i, c in enumerate(cb["codes"])]
    payload = {"task": task, "title": title, "version": cb["version"], "rules": cb["rules"], "codes": codes,
               "units": units, "note": note, "audit": audit}
    html = TEMPLATE.replace("/*DATA*/", json.dumps(payload, ensure_ascii=False).replace("</", "<\\/"))
    path.write_text(html, encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit", action="store_true")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    s = pd.read_csv(HERE / "data" / "sessions.csv")
    val = s[s.split == "val"][["participant_no", "task_type"]]
    cbr = json.loads((HERE / "codebook" / "codebook_reflections.json").read_text())
    cbt = json.loads((HERE / "codebook" / "codebook_turns.json").read_text())

    # Same construction and seed as 06_validation_package.py, so units and order match the workbooks.
    r = pd.read_csv(HERE / "data" / "reflections.csv").fillna("").merge(val, on=["participant_no", "task_type"])
    r = r.iloc[rng.permutation(len(r))].reset_index(drop=True)
    t = pd.read_csv(HERE / "data" / "turns.csv").fillna("").merge(val, on=["participant_no", "task_type"])
    t = t.sort_values(["participant_no", "task_type", "cycle"])
    t["own_earlier"] = [" || ".join(t[(t.participant_no == p) & (t.task_type == k) & (t.cycle < c)].text)
                        for p, k, c in zip(t.participant_no, t.task_type, t.cycle)]
    keys = t[["participant_no", "task_type"]].drop_duplicates().iloc[rng.permutation(len(val))]
    t = keys.merge(t, on=["participant_no", "task_type"], how="left")
    rr = r.sample(frac=0.2, random_state=SEED).sample(frac=1, random_state=SEED + 1)
    tt = t.sample(frac=0.2, random_state=SEED).sample(frac=1, random_state=SEED + 1)

    blind = "Blind coding: do not open outputs/ or the manuscript's findings before you finish."
    build(OUT / "val_reflections.html", "val_reflections", f"Reflections · validation split ({len(r)} units)", cbr, units_reflections(r), blind)
    build(OUT / "val_turns.html", "val_turns", f"Chat turns · validation split ({len(t)} turns)", cbt, units_turns(t), blind)
    rec = "Re-coding: at least 14 days after the first pass, without looking at your first pass."
    build(OUT / "recode_reflections.html", "recode_reflections", f"Re-coding · reflections ({len(rr)} units)", cbr, units_reflections(rr), rec)
    build(OUT / "recode_turns.html", "recode_turns", f"Re-coding · chat turns ({len(tt)} turns)", cbt, units_turns(tt), rec)
    print(f"blind apps: reflections {len(r)}, turns {len(t)}; recode {len(rr)}/{len(tt)} -> {OUT}")

    if args.audit:
        for cbname, cb, df, maker in [("reflections", cbr, pd.read_csv(HERE / "data" / "reflections.csv").fillna(""), units_reflections),
                                      ("turns", cbt, None, units_turns)]:
            lab = pd.read_csv(HERE / "outputs" / f"labels_{cbname}.csv").set_index("unit_id")
            sparse = [c for c in lab.columns if lab[c].sum() < SPARSE_N]
            pos = lab[lab[sparse].sum(axis=1) > 0]
            if cbname == "turns":
                tt_all = pd.read_csv(HERE / "data" / "turns.csv").fillna("").sort_values(["participant_no", "task_type", "cycle"])
                tt_all["own_earlier"] = [" || ".join(tt_all[(tt_all.participant_no == p) & (tt_all.task_type == k) & (tt_all.cycle < c)].text)
                                         for p, k, c in zip(tt_all.participant_no, tt_all.task_type, tt_all.cycle)]
                df = tt_all
            sub = df[df.unit_id.isin(pos.index)].sample(frac=1, random_state=SEED)
            audit = {"codes": sparse, "llm": {u: [c for c in sparse if pos.loc[u, c] == 1] for u in sub.unit_id}}
            build(OUT / f"audit_{cbname}.html", f"audit_{cbname}", f"Audit of sparse codes · {cbname} ({len(sub)} units)", cb, maker(sub),
                  "Audit (not blind): for each unit, confirm or reject the codes the LLM applied. Do this only after the blind first pass.", audit)
            print(f"audit {cbname}: {len(sub)} units, sparse codes {sparse}")


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Coding app</title>
<style>
:root{--ink:#1d2330;--mute:#5d6576;--line:#e3e6ec;--bg:#f6f7f9;--card:#fff;--acc:#3557A6;--accbg:#eaf0fb;--warn:#b5481d}
*{box-sizing:border-box}html,body{margin:0;height:100%}
body{font:14px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif;color:var(--ink);background:var(--bg);display:flex;flex-direction:column}
header{display:flex;align-items:center;gap:16px;padding:10px 20px;background:var(--card);border-bottom:1px solid var(--line)}
header h1{font-size:15px;margin:0;font-weight:600}header .meta{color:var(--mute);font-size:12px}
.prog{flex:1;height:6px;background:var(--line);border-radius:3px;overflow:hidden}.prog>i{display:block;height:100%;background:var(--acc);width:0}
header input{border:1px solid var(--line);border-radius:6px;padding:5px 8px;width:130px;font:inherit}
button{font:inherit;border:1px solid var(--line);background:var(--card);border-radius:6px;padding:5px 10px;cursor:pointer}
button.pri{background:var(--acc);color:#fff;border-color:var(--acc)}button:disabled{opacity:.4}
main{flex:1;display:grid;grid-template-columns:minmax(0,1fr) 420px;min-height:0}
#unit{overflow:auto;padding:22px 28px}#codes{overflow:auto;border-left:1px solid var(--line);background:var(--card);padding:14px 16px}
.stmt{font-size:12px;color:var(--mute);text-transform:uppercase;letter-spacing:.04em}.stmt b{display:block;text-transform:none;letter-spacing:0;color:var(--ink);font-size:15px;margin:2px 0 14px}
.uid{float:right;font:12px ui-monospace,Menlo,monospace;color:var(--mute)}
.qa{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 14px;margin:0 0 10px}
.qa .q{font-size:12px;color:var(--mute);margin-bottom:4px}.qa .a{white-space:pre-wrap}.qa .a:empty:after{content:"(no answer)";color:#aab}
.ctx{font-size:13px;color:var(--mute)}.ctx h3{font-size:12px;margin:12px 0 6px;color:var(--mute);font-weight:600;text-transform:uppercase;letter-spacing:.04em}
.bub{background:#eef0f4;border-radius:10px;padding:8px 12px;margin:0 0 6px;white-space:pre-wrap}.bub.me{background:#fff;border:1px dashed var(--line)}
.bub small{display:block;font-weight:600;color:#444;margin-bottom:2px}
.target{background:var(--accbg);border:2px solid var(--acc);border-radius:10px;padding:12px 14px;font-size:16px;white-space:pre-wrap;margin-top:14px}
.target small{display:block;font-size:11px;font-weight:600;color:var(--acc);text-transform:uppercase;letter-spacing:.05em;margin-bottom:4px}
.grp{font-size:11px;text-transform:uppercase;letter-spacing:.05em;color:var(--mute);margin:12px 0 4px}
.code{display:grid;grid-template-columns:22px 18px 1fr 20px;align-items:start;gap:6px;padding:6px 6px;border-radius:6px;cursor:pointer;user-select:none}
.code:hover{background:#f3f5f8}.code.on{background:var(--accbg)}.code.llm{outline:2px dashed #c08a12}
.code kbd{font:11px ui-monospace,Menlo,monospace;border:1px solid var(--line);border-radius:4px;text-align:center;color:var(--mute);padding:1px 0}
.code input{margin:3px 0 0}.code .lab b{font-weight:600}.code .lab span{display:block;color:var(--mute);font-size:12px}
.code .def{grid-column:3/5;display:none;font-size:12px;color:#333;background:#fafbfc;border:1px solid var(--line);border-radius:6px;padding:6px 8px;margin-top:2px}
.code .def p{margin:0 0 4px}.code.open .def,.showall .code .def{display:block}
.code .info{color:var(--mute);font-size:13px;text-align:center}
textarea{width:100%;min-height:48px;border:1px solid var(--line);border-radius:6px;padding:6px;font:inherit;margin-top:6px}
footer{display:flex;gap:10px;align-items:center;padding:10px 20px;background:var(--card);border-top:1px solid var(--line)}
footer .sp{flex:1}.hint{font-size:12px;color:var(--mute)}.warn{color:var(--warn);font-size:12px}
#gate{position:fixed;inset:0;background:rgba(20,24,34,.55);display:flex;align-items:center;justify-content:center}
#gate>div{background:#fff;border-radius:12px;padding:26px 30px;max-width:560px}#gate h2{margin:0 0 8px;font-size:18px}
#gate input{font:inherit;padding:7px 10px;border:1px solid var(--line);border-radius:6px;width:200px}
.flag{font-size:12px;color:var(--mute);display:flex;align-items:center;gap:6px}
</style></head><body>
<header><div><h1 id="title"></h1><div class="meta" id="meta"></div></div><div class="prog"><i id="bar"></i></div>
<span class="meta" id="count"></span><button id="defs" title="Show all definitions (?)">Definitions</button>
<button id="exp" class="pri">Export CSV</button><label class="meta"><input type="file" id="imp" accept=".csv" hidden><button onclick="document.getElementById('imp').click()">Import</button></label></header>
<main><section id="unit"></section><aside id="codes"></aside></main>
<footer><button id="prev">&larr; Prev</button><button id="next" class="pri">Next &rarr;</button>
<label class="flag"><input type="checkbox" id="unsure"> unsure about this unit</label>
<span class="warn" id="warn"></span><span class="sp"></span>
<span class="hint">Keys: shortcut letter toggles a code · ← → move · Enter next · ? definitions · the app saves as you go</span></footer>
<div id="gate"><div><h2 id="gtitle"></h2><p id="gnote"></p><p class="hint" id="grules"></p>
<p>Coder initials: <input id="coder" placeholder="e.g., SL"> <button class="pri" id="start">Start</button></p></div></div>
<script>
const D=/*DATA*/;
const $=s=>document.querySelector(s);let coder="",i=0,S={},t0=Date.now();
const key=()=>`coding:${D.task}:v${D.version}:${coder}`;
function load(){try{S=JSON.parse(localStorage.getItem(key()))||{}}catch(e){S={}};i=S.__pos||0}
function save(){S.__pos=i;localStorage.setItem(key(),JSON.stringify(S))}
function cur(){const u=D.units[i];return S[u.id]||(S[u.id]={codes:[],notes:"",unsure:false,secs:0})}
function esc(s){return String(s??"").replace(/[&<>]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;"}[c]))}
function renderUnit(){const u=D.units[i];let h=`<span class="uid">${u.id}</span><div class="stmt">Statement<b>${esc(u.statement)}</b></div>`;
 if(u.kind==="reflection"){h+=u.qs.map(q=>`<div class="qa"><div class="q">${esc(q.q)}</div><div class="a">${esc(q.a)}</div></div>`).join("")}
 else{h+=`<div class="ctx">`;if(u.earlier.length){h+=`<h3>Participant's earlier messages</h3>`+u.earlier.map(e=>`<div class="bub me">${esc(e)}</div>`).join("")}
  if(u.cycle>1){h+=`<h3>Agents' previous replies</h3>`+u.agents.map((a,k)=>`<div class="bub"><small>Agent ${k+1}</small>${esc(a)}</div>`).join("")}
  else h+=`<h3>Cycle 1</h3><div class="hint">First message of the discussion; the agents have not spoken yet.</div>`;
  h+=`</div><div class="target"><small>Code this message · cycle ${u.cycle}</small>${esc(u.text)}</div>`}
 $("#unit").innerHTML=h;$("#unit").scrollTop=0}
function renderCodes(){const c=cur(),u=D.units[i];const llm=D.audit?(D.audit.llm[u.id]||[]):[];let g="",h="";
 if(D.audit)h+=`<div class="warn">Audit mode. Dashed outline = code applied by the LLM. Keep the box ticked to confirm it, or untick it to reject.</div>`;
 for(const k of D.codes){if(D.audit&&!D.audit.codes.includes(k.id))continue;
  if(k.group&&k.group!==g){g=k.group;h+=`<div class="grp">${g}</div>`}
  h+=`<div class="code ${c.codes.includes(k.id)?"on":""} ${llm.includes(k.id)?"llm":""}" data-id="${k.id}"><kbd>${k.key}</kbd><input type="checkbox" ${c.codes.includes(k.id)?"checked":""} tabindex="-1">
  <div class="lab"><b>${k.id}</b><span>${esc(k.label)}</span></div><div class="info" title="definition">ⓘ</div>
  <div class="def"><p>${esc(k.definition)}</p><p><b>Include:</b> ${esc(k.include)}</p><p><b>Exclude:</b> ${esc(k.exclude)}</p></div></div>`}
 h+=`<div class="grp">Notes</div><textarea id="notes" placeholder="Anything unusual, or a reason for a hard call">${esc(c.notes)}</textarea>`;
 $("#codes").innerHTML=h;$("#unsure").checked=c.unsure;
 document.querySelectorAll(".code").forEach(el=>{el.onclick=e=>{if(e.target.classList.contains("info")){el.classList.toggle("open");return}toggle(el.dataset.id)}});
 $("#notes").oninput=e=>{cur().notes=e.target.value;save()};check()}
function check(){const c=cur();let w="";if(c.codes.includes("MINIMAL")&&c.codes.length>1)w="MINIMAL excludes every other code.";$("#warn").textContent=w}
function toggle(id){const c=cur();c.codes=c.codes.includes(id)?c.codes.filter(x=>x!==id):[...c.codes,id];c.touched=true;save();renderCodes()}
function progress(){const done=D.units.filter(u=>S[u.id]&&S[u.id].touched).length;$("#bar").style.width=(100*done/D.units.length)+"%";
 $("#count").textContent=`${i+1} / ${D.units.length} · coded ${done}`;$("#prev").disabled=i===0}
function go(d){const c=cur();c.secs+=Math.round((Date.now()-t0)/1000);if(d>0)c.touched=true;t0=Date.now();i=Math.max(0,Math.min(D.units.length-1,i+d));save();show()}
function show(){renderUnit();renderCodes();progress()}
function csv(){const ids=D.codes.map(c=>c.id);const rows=[["unit_id","coder","task","codebook_version",...ids,"unsure","notes","seconds","audit_llm_codes"].join(",")];
 for(const u of D.units){const c=S[u.id]||{codes:[],notes:"",unsure:false,secs:0};const q=s=>`"${String(s).replace(/"/g,'""')}"`;
  rows.push([u.id,coder,D.task,D.version,...ids.map(k=>c.codes.includes(k)?1:0),c.unsure?1:0,q(c.notes||""),c.secs||0,q(D.audit?(D.audit.llm[u.id]||[]).join(" "):"")].join(","))}
 const left=D.units.filter(u=>!(S[u.id]&&S[u.id].touched)).length;if(left&&!confirmExport(left))return;
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([rows.join("\n")],{type:"text/csv"}));
 a.download=`${D.task}_${coder}_${new Date().toISOString().slice(0,10)}.csv`;a.click()}
function confirmExport(left){$("#warn").textContent=`${left} units not yet visited; exported anyway (unvisited units count as all-zero).`;return true}
$("#imp").onchange=e=>{const f=e.target.files[0];if(!f)return;f.text().then(txt=>{const L=txt.trim().split(/\r?\n/),H=L[0].split(",");const ids=D.codes.map(c=>c.id);
 for(const line of L.slice(1)){const v=line.match(/("([^"]|"")*"|[^,]*)(,|$)/g).map(x=>x.replace(/,$/,"").replace(/^"|"$/g,"").replace(/""/g,'"'));
  const r=Object.fromEntries(H.map((h,k)=>[h,v[k]]));if(!r.unit_id)continue;
  S[r.unit_id]={codes:ids.filter(k=>r[k]==="1"),notes:r.notes||"",unsure:r.unsure==="1",secs:+r.seconds||0,touched:true}}save();show()})};
$("#defs").onclick=()=>document.body.classList.toggle("showall");$("#exp").onclick=csv;$("#prev").onclick=()=>go(-1);$("#next").onclick=()=>go(1);
$("#unsure").onchange=e=>{cur().unsure=e.target.checked;save()};
document.addEventListener("keydown",e=>{if(e.target.tagName==="TEXTAREA"||e.target.tagName==="INPUT"||$("#gate").style.display!=="none")return;
 if(e.key==="ArrowRight"||e.key==="Enter"){go(1);e.preventDefault()}else if(e.key==="ArrowLeft")go(-1);else if(e.key==="?")document.body.classList.toggle("showall");
 else{const k=D.codes.find(c=>c.key===e.key.toLowerCase());if(k&&(!D.audit||D.audit.codes.includes(k.id)))toggle(k.id)}});
$("#title").textContent=D.title;$("#meta").textContent=`codebook v${D.version}`;document.title=D.title;
$("#gtitle").textContent=D.title;$("#gnote").textContent=D.note;$("#grules").innerHTML="<b>Rules.</b> "+D.rules.map(esc).join(" ");
$("#start").onclick=()=>{coder=$("#coder").value.trim().replace(/[^A-Za-z0-9_-]/g,"");if(!coder)return;load();
 if(D.audit)for(const u of D.units){if(!S[u.id])S[u.id]={codes:[...(D.audit.llm[u.id]||[])],notes:"",unsure:false,secs:0}}
 $("#gate").style.display="none";$("#meta").textContent=`codebook v${D.version} · coder ${coder}`;show()};
$("#coder").addEventListener("keydown",e=>{if(e.key==="Enter")$("#start").click()});
</script></body></html>
"""

if __name__ == "__main__":
    main()

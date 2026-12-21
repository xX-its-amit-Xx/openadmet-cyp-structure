"""Builds the presentation kit (story deck /deck, one-slider /present, instant pitch /pitch) as static HTML.
Output: C:/Temp/cyp_structure/site/{deck,present,pitch}.html (NOT in the public repo: the deck carries private post-hoc numbers).
Every number below traces to a repo finding (docs/FINDING_*.md, docs/FINAL_REPORT_structure_track.md) or to the private
POSTHOC-CYP.md. Run: python scripts/viz/build_kit.py. No Blender needed: 3D hero assets are a TODO that waits for guard OK."""
import html
from pathlib import Path
OUT = Path("C:/Temp/cyp_structure/site"); OUT.mkdir(parents=True, exist_ok=True)
UPDATED = "2026-12-21"

CSS = """:root{--bg:#0b0f17;--fg:#e8edf5;--mut:#93a1b8;--acc:#ffb347;--acc2:#5fd4c4;--bad:#ff6b6b;--card:#131a27}
*{box-sizing:border-box}html{scroll-behavior:smooth}body{margin:0;background:var(--bg);color:var(--fg);font:18px/1.5 system-ui,Segoe UI,sans-serif}
section{min-height:100vh;padding:8vh 6vw;display:flex;flex-direction:column;justify-content:center;border-bottom:1px solid #1d2636}
h1{font-size:clamp(34px,6vw,72px);line-height:1.05;margin:0 0 .4em}h2{font-size:clamp(26px,4vw,48px);margin:0 0 .5em}
.big{font-size:clamp(60px,14vw,170px);font-weight:800;color:var(--acc);line-height:1}.mut{color:var(--mut)}.acc2{color:var(--acc2)}
.bar{height:34px;border-radius:6px;background:linear-gradient(90deg,var(--acc2),var(--acc));width:0;transition:width 1.2s ease}
.row{display:grid;grid-template-columns:minmax(120px,26%) 1fr 70px;gap:12px;align-items:center;margin:10px 0}
.card{background:var(--card);border-radius:14px;padding:18px 22px;margin:8px 0}ul{margin:.3em 0 0 1.1em}li{margin:.35em 0}
.date{position:fixed;right:10px;bottom:6px;font-size:12px;color:var(--mut)}.tag{font-size:13px;color:var(--mut);letter-spacing:.08em;text-transform:uppercase}
nav{position:fixed;top:0;left:0;right:0;padding:8px 14px;background:#0b0f17cc;backdrop-filter:blur(6px);font-size:13px;z-index:5}nav a{color:var(--mut);margin-right:12px;text-decoration:none}
.fade{opacity:0;transform:translateY(24px);transition:all .8s}.fade.in{opacity:1;transform:none}
svg text{fill:var(--fg);font-size:13px}"""
JS = """const io=new IntersectionObserver(es=>es.forEach(e=>{if(e.isIntersecting){e.target.classList.add('in');e.target.querySelectorAll('.bar').forEach(b=>b.style.width=b.dataset.w+'%')}}),{threshold:.35});
document.querySelectorAll('.fade,section').forEach(x=>io.observe(x));"""

def bars(rows, mx=0.7):
    out = ""
    for name, v, note in rows:
        out += f'<div class="row"><div>{html.escape(name)}</div><div><div class="bar" data-w="{v/mx*100:.1f}"></div></div><div>{v:.3f}</div></div>'
    return out

HEART = """<svg viewBox="0 0 320 200" width="100%" style="max-width:520px"><rect width="320" height="200" rx="14" fill="#131a27"/>
<circle cx="110" cy="100" r="34" fill="#c0392b"/><text x="92" y="105">heme Fe</text>
<path d="M150 100 L205 100" stroke="#5fd4c4" stroke-width="3" stroke-dasharray="6 5"/><text x="150" y="88">2.2 A</text>
<g fill="#ffb347"><circle cx="230" cy="100" r="9"/><circle cx="252" cy="82" r="9"/><circle cx="262" cy="112" r="9"/><circle cx="284" cy="96" r="9"/></g>
<text x="205" y="150">ligand N donor</text><text x="40" y="40">Right place, wrong way round</text></svg>"""

# (id, kind, title, html_body) ; kind: hook/problem/built/data/contrib/ask/more
S = []
def add(i, kind, title, body): S.append((i, kind, title, body))
add("s1","hook","A drug molecule sits in a pocket. We put it in the right place and facing the wrong way.",
    f'<p class="mut">CYP3A4 is the liver enzyme that breaks down about half of all drugs. OpenADMET asked: predict where 20 unseen molecules sit inside it.</p>{HEART}')
add("s2","problem","The one number: 71%",
    '<div class="big">71%</div><p>of the time, the pocket that a co-folding AI model builds is too small for the true ligand. Three residues (Phe215, Arg212, Phe304) cause 83% of the clashes. The real pocket is a flexible loop that moves; the model keeps it rigid.</p>')
add("s3","built","What we built",
    '<ul><li>Boltz-2 with the heme tied to Cys442, run 20 times per ligand (400 poses per 20 ligands on Explorer)</li><li>A pose picker with no fitted parameters: pick the pose most like what other, independently trained engines predict (Chamfer medoid in the heme frame)</li><li>A validity gate (PoseBusters): one failed check zeroes a pose, so we never ship a failing one</li></ul>')
add("s4","data","What each piece was worth (LDDT-PLI, higher is better)",
    bars([("Boltz confidence pick",0.5706,""),("Random pick",0.5769,""),("Cross-engine consensus",0.6164,""),("Best pose in pool (oracle)",0.6975,"")])+
    '<p class="mut">Validation, 87 ligands. Boltz\'s own confidence ranks poses worse than chance. Consensus beats random by +0.038 (noise floor +0.014).</p>')
add("s5","data","On the released truth (20 test ligands), the engines are tied",
    bars([("Mol-1 random",0.468,""),("Boltz-2 random",0.473,""),("Protenix-v2 random",0.483,""),("Protenix random",0.494,""),("Shipped selector",0.516,""),("All three engines, best pose",0.650,"")])+
    '<p class="mut">Every paired difference between engines includes 0, Mol-1 included (job completed 2026-12-20; OpenDDE is queued). The selector helped (+0.043). Loss is 86% generation: no pose in the pool is good.</p>')
add("s6","contrib","Key contributions",
    '<ul><li>A measured null for steering, physics scoring and ~30 priors: each tested before use, each failing honestly</li><li>A noise floor (+0.014) that makes small gains provable or not</li><li>Cross-engine consensus with nothing fitted, +0.038 validation, +0.043 test</li><li>A ten-item "innovations" and "crazy ideas" list in the final report, including DNA/RNA models and DEL data surveyed but not run</li></ul>')
add("s7","contrib","What did not work, and why that is the finding",
    '<ul><li>Forcing the iron contact: -0.028 (the heme bond alone already gives 84% right geometry)</li><li>Fine-tuning on P450 pairs: -0.03</li><li>Public ligand priors: unusable (median Tanimoto 0.19)</li><li>A second engine did not decorrelate errors (rho +0.45 to +0.47)</li></ul>')
add("s8","more","Would a PXR-trained pick have predicted this?",
    '<p>No for the engine, yes for the process. PXR\'s engine order did not predict CYP\'s; the selector, the validity gate and the generation-limited diagnosis all transferred. Two targets: a hypothesis, five predictions written down for the next challenge.</p>')
add("s9","ask","The ask",
    '<h2>Next challenge: record the features before unblinding.</h2><p>Mol-1 on the 20 test ligands is done and tied with the others; OpenDDE is queued on Explorer (free, public GPUs). A third challenge turns the picker from a guess into evidence.</p>')


# Click-in-place glossary (project rule 2026-12-13: every term of art and number opens a pop-over: plain definition, how measured, provenance).
# prov = our script/data file; lit = literature. "lit" entries are from memory of the field and NOT yet re-checked against the papers.
G = {
 "71%": ("Share of poses in which the true ligand clashes with the model's own protein (pocket too small).",
         "Crystal ligand placed into each model pocket; clash = atoms closer than the van der Waals limit. Validation poses, see FINDING list.",
         "docs/ (pocket-excludes-truth finding); scripts/postmortem/", "lit: n/a (own measurement)"),
 "Boltz-2": ("A neural network that predicts the 3D structure of a protein with a small molecule bound (co-folding).",
         "Run 20 times per ligand, different random seeds, on Explorer; heme tied to Cys442 by an explicit bond.",
         "scripts/cofold/, FINDING_001", "lit: Passaro et al. 2025 (Boltz-2), not re-read"),
 "LDDT-PLI": ("Score 0-1 for how well the ligand's contacts with the protein match the true structure; needs no alignment. Higher is better.",
         "Computed per ligand against the crystal; averaged over ligands. Our scorer vs the portal's may differ by about 0.06 (the 'mdl' reading).",
         "src/cypstruct/pose.py (lddt_pli)", "lit: LDDT, Mariani et al. 2013; ligand version from CASP assessments, not re-read"),
 "PoseBusters": ("A checklist of physical-sanity tests on a predicted pose (bond lengths, clashes, etc.). One failed check scores the pose 0.",
         "22 checks per pose; we keep only passing poses before picking.",
         "src/cypstruct/ (gate), FINAL_REPORT", "lit: Buttenschoen et al. 2024, not re-read"),
 "Chamfer medoid": ("Pick the pose whose atoms are, on average, closest to the poses other engines predicted: the 'most agreed-with' pose.",
         "Mean nearest-atom distance after aligning on the heme. No fitted parameters.",
         "src/cypstruct/xengine.py select()", "lit: Chamfer distance, generic; medoid selection, generic"),
 "noise floor": ("How big a gain random chance alone can fake. Anything below it cannot be told apart from luck.",
         "Score random features 4,000 times, take the 95th percentile: +0.014.",
         "FINDING_007", "lit: permutation-null idea, generic"),
 "+0.038": ("Gain of the consensus pick over a random pick, validation set (87 ligands).",
         "Selected 0.6164 vs random baseline; null 99th percentile +0.0179, 0 of 4,000 random draws reached it.",
         "FINDING_011/012", "lit: n/a"),
 "+0.043": ("Gain of the shipped selector over the mean of PoseBusters-passing Boltz-2 poses on the 20 released test truths.",
         "n=20 ligands; descriptive, post hoc, not pre-registered as a test.",
         "POSTHOC-CYP.md (private), scripts/postmortem/posthoc_cyp.py", "lit: n/a"),
 "86%": ("Share of the gap to a perfect score that comes from generation (no good pose exists) rather than selection.",
         "Oracle (best pose in pool) vs random vs selected on the 20 test ligands.",
         "POSTHOC-CYP.md (private)", "lit: n/a"),
 "oracle": ("The score you would get if you always picked the best pose in the pool; an upper bound that needs the answer.",
         "Max over pool per ligand, averaged. 0.6975 validation; 0.650 for all three engines on test.",
         "scripts/postmortem/", "lit: generic"),
 "0.5706": ("Validation score when picking Boltz's highest-confidence pose.", "87 ligands, unsteered pool.", "FINDING_001", "lit: n/a"),
 "0.5769": ("Validation score when picking a pose at random.", "87 ligands, mean over random draws.", "FINDING_001", "lit: n/a"),
 "0.6164": ("Validation score of the cross-engine consensus pick.", "87 ligands.", "FINDING_011", "lit: n/a"),
 "0.6975": ("Validation oracle: best pose in the pool.", "87 ligands.", "FINDING_001", "lit: n/a"),
 "heme": ("The iron-containing ring at the enzyme's centre where most drugs bind and get oxidised.", "Cys442 sulfur bonds to the iron; 83 of 101 deposited ligands touch the iron.", "FINDING_001 (reference set)", "lit: P450 biochemistry, textbook"),
 "Explorer": ("A university GPU cluster (Slurm), where the Boltz pools run.", "Public partitions only; 2-GPU fair-use cap.", "STATE.md", "lit: n/a"),
}
# per-slide likely questions: (question, answer)
Q = {
 "s1":[("Why does the wrong orientation matter if the location is right?","LDDT-PLI scores contacts; a flipped ligand touches the wrong residues, so the score collapses.")],
 "s2":[("Is 71% from the test set?","No: from validation poses placed against crystals; the test truths were released later.")],
 "s3":[("Why not just pick Boltz's most confident pose?","Its confidence ranks poses at chance (rho about 0); picking it scored below random.")],
 "s4":[("Is +0.038 real?","It beats a +0.014 noise floor and 0 of 4,000 random draws, but it is one validation set of 87 ligands.")],
 "s5":[("Why call the engines tied?","Every paired difference between engines includes 0 on 20 ligands; n=20 cannot separate them.")],
 "s6":[("What is the most reusable piece?","The cross-engine consensus selector and the noise floor method.")],
 "s7":[("Was fine-tuning properly tested?","One dose-series, monotonic worse (-0.03); other arms were not run.")],
 "s8":[("Can you choose engines by target?","Only a hypothesis: two targets, five predictions written down.")],
 "s9":[("What is queued?","OpenDDE on the same 20 ligands (Mol-1 finished: tied within noise, 10 poses per ligand).")],
}
import re as _re
def link_terms(body):
    """Wrap the first occurrence of each glossary term in body text (outside tags) with a click-in-place span."""
    for k in sorted(G, key=len, reverse=True):
        parts = _re.split(r'(<[^>]+>)', body); done = False
        for j in range(0, len(parts), 2):
            if k in parts[j] and 'class="term"' not in parts[j]:
                parts[j] = parts[j].replace(k, f'<span class="term" data-k="{html.escape(k)}">{k}</span>', 1); done = True; break
        if done: body = "".join(parts)
    return body
GJSON = __import__("json").dumps({k: list(v) for k, v in G.items()})
POP_CSS = ".term{border-bottom:1px dotted var(--acc2);cursor:help}.pop{position:fixed;left:50%;bottom:4vh;transform:translateX(-50%);max-width:640px;width:90vw;background:#1b2536;border:1px solid var(--acc2);border-radius:12px;padding:14px 18px;font-size:15px;z-index:9;display:none}.pop b{color:var(--acc)}details.q{margin-top:1em;font-size:15px;color:var(--mut)}details.q summary{cursor:pointer;color:var(--acc2)}"
POP_JS = "const G=%s;const pop=document.createElement('div');pop.className='pop';document.body.appendChild(pop);document.addEventListener('click',e=>{const t=e.target.closest('.term');if(!t){pop.style.display='none';return}const g=G[t.dataset.k];pop.innerHTML='<b>'+t.dataset.k+'</b><br>'+g[0]+'<br><b>How measured:</b> '+g[1]+'<br><b>Our files:</b> '+g[2]+'<br><b>Literature:</b> '+g[3];pop.style.display='block';e.stopPropagation()},true);" % GJSON

def page(title, slides, nav):
    secs = ""
    for i, kind, t, body in slides:
        qs = "".join(f"<p><b>{html.escape(q)}</b><br>{html.escape(a)}</p>" for q, a in Q.get(i, []))
        secs += f'<section id="{i}"><div class="tag">{kind}</div><h2 class="fade">{html.escape(t)}</h2><div class="fade">{link_terms(body)}<details class="q"><summary>likely questions</summary>{qs}</details></div></section>'
    n = "".join(f'<a href="{h}">{l}</a>' for h, l in nav)
    return f'<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{CSS}{POP_CSS}</style></head><body><nav>{n}</nav>{secs}<div class="date">updated {UPDATED}</div><script>{JS}{POP_JS}</script></body></html>'

NAV = [("deck.html","story deck"),("present.html","one-slider"),("pitch.html","pitch")]
(OUT/"deck.html").write_text(page("CYP3A4 structure track: story deck", S, NAV), encoding="utf-8")
(OUT/"present.html").write_text(page("CYP3A4 structure track: one-slider", [s for s in S if s[0] in ("s1","s2","s4","s5","s6","s9")], NAV), encoding="utf-8")
(OUT/"pitch.html").write_text(page("CYP3A4 structure track: pitch", [s for s in S if s[0] in ("s1","s2","s3","s5","s9")], NAV), encoding="utf-8")
print("wrote", [p.name for p in OUT.glob("*.html")])

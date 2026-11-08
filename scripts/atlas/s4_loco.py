"""W9 step 4: leave-one-challenge-out classifiers (residue and ligand level) per Amendment 3. python -P scripts/atlas/s4_loco.py"""
import sys, json
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from scipy.stats import rankdata
rng = np.random.default_rng(0)
R = pd.read_csv(OUT / "residues.csv"); L = pd.read_csv(OUT / "ligands.csv")
for k in ("helix", "strand", "loop"): R["reg_" + k] = (R.region == k).astype(int)
for k in ("hydrophobic", "aromatic", "polar", "charged"): R["rt_" + k] = (R.rtype == k).astype(int)
RF = ["d_lig", "reg_helix", "reg_strand", "gating", "Bz", "occ_lt1", "template_cov", "rt_hydrophobic", "rt_aromatic", "rt_polar", "rt_charged"]
LF = ["n_heavy", "rotb", "tpsa", "clogp", "rings", "fsp3", "charge", "stereo", "n_polar", "buried_frac", "pocket_template_cov", "pocket_Bz", "pocket_loop_frac", "lig_Bz", "max_tanimoto_prior"]

def auc(y, s):
    return roc_auc_score(y, s) if 0 < y.sum() < len(y) else np.nan

def fit_pred(tr, te, feats, lab):
    mu, sd = tr[feats].mean(), tr[feats].std().replace(0, 1)
    f = lambda d: ((d[feats] - mu) / sd).fillna(0).values
    m = LogisticRegression(C=0.1, class_weight="balanced", max_iter=1000).fit(f(tr), tr[lab]); return m.decision_function(f(te)), m

def boot_ci(df, score, lab, grp, n=2000):
    ids = df[grp].unique(); g = {k: v for k, v in df.groupby(grp)}; out = []
    for _ in range(n):
        s = rng.choice(ids, len(ids)); d = pd.concat([g[i] for i in s]); a = auc(d[lab].values, d[score].values)
        if a == a: out.append(a)
    return np.percentile(out, [2.5, 97.5])

def within_auc(df, score, lab, grp):
    a = [auc(d[lab].values, d[score].values) for _, d in df.groupby(grp)]; a = [x for x in a if x == x]; return float(np.mean(a)), len(a)

def perm_p(df, score, lab, grp, obs, n=2000, unit="residue"):
    s = df[score].values; y = df[lab].values; cnt = 0
    if unit == "ligand":
        for _ in range(n): cnt += auc(rng.permutation(y), s) >= obs
    else:
        idx = [np.where(df[grp].values == k)[0] for k in df[grp].unique()]
        for _ in range(n):
            yp = y.copy()
            for ix in idx: yp[ix] = rng.permutation(y[ix])
            cnt += auc(yp, s) >= obs
    return (cnt + 1) / (n + 1)

res = {}; coef = {}
def run(unit, D, feats, lab, grp, tag):
    out = {}
    for tr_c, te_c in (("PXR", "CYP3A4"), ("CYP3A4", "PXR")):
        tr = D[D.challenge == tr_c].dropna(subset=[lab]); te = D[D.challenge == te_c].dropna(subset=[lab]).copy()
        fs = [f for f in feats if tr[f].notna().any() and te[f].notna().any()]
        te["score"], m = fit_pred(tr, te, fs, lab)
        a = auc(te[lab].values, te.score.values); ci = boot_ci(te, "score", lab, grp, 1000 if unit == "residue" else 2000)
        p = perm_p(te, "score", lab, grp, a, 500 if unit == "residue" else 2000, unit)
        wa = within_auc(te, "score", lab, grp) if unit == "residue" else (np.nan, 0)
        sd = {}
        for f in fs:  # single-descriptor AUC, sign fixed by train challenge
            at = auc(tr[lab].values, tr[f].fillna(tr[f].median()).values); sg = 1 if at >= 0.5 else -1
            sd[f] = (sg, float(auc(te[lab].values, sg * te[f].fillna(te[f].median()).values)))
        out[f"{tr_c}->{te_c}"] = dict(auc=a, ci=[float(ci[0]), float(ci[1])], perm_p=p, within_structure_auc=wa[0], n_test=int(len(te)), n_pos=int(te[lab].sum()), n_groups=int(te[grp].nunique()),
                                      features=fs, single=sd, coef=dict(zip(fs, map(float, m.coef_[0]))))
    # within-challenge grouped CV ceiling
    for c in ("PXR", "CYP3A4"):
        d = D[D.challenge == c].dropna(subset=[lab]).reset_index(drop=True); fs = [f for f in feats if d[f].notna().any()]
        sc = np.full(len(d), np.nan)
        for a_, b_ in GroupKFold(5).split(d, groups=d[grp]):
            sc[b_], _ = fit_pred(d.iloc[a_], d.iloc[b_], fs, lab)
        out[f"cv_{c}"] = dict(auc=float(auc(d[lab].values, sc)), n=int(len(d)))
    res[tag] = out
    print(tag, {k: (round(v["auc"], 3), v.get("ci"), v.get("perm_p")) for k, v in out.items()}, flush=True)

run("residue", R, RF, "hard", "id", "residue_hard_sc2A")
R["hard3"] = (R.sc_rmsd >= 3.0).astype(int); run("residue", R, RF, "hard3", "id", "residue_hard_sc3A_sensitivity")
Rp = R[R.d_lig <= 6.0]; run("residue", Rp, [f for f in RF if f != "d_lig"], "hard", "id", "residue_hard_pocket6A_sensitivity")
L2 = L.dropna(subset=["max_tanimoto_prior", "tpsa"]).copy()
run("ligand", L2, LF, "hard", "id", "ligand_hard_shipped")
run("ligand", L2, LF, "hard_oracle", "id", "ligand_hard_oracle")
L2["hard_mdl_f"] = np.where(L2.challenge == "CYP3A4", (L2.shipped_mdl < 0.5).astype(int), L2.hard); run("ligand", L2, LF, "hard_mdl_f", "id", "ligand_hard_shipped_mdl_reading")
json.dump(res, open(OUT / "loco_results.json", "w"), indent=1, default=float)
# compact single-descriptor table
rows = []
for tag, o in res.items():
    for d, v in o.items():
        if "single" in v:
            for f, (sg, a) in v["single"].items(): rows.append(dict(analysis=tag, direction=d, feature=f, sign=sg, auc=round(a, 3)))
pd.DataFrame(rows).to_csv(OUT / "loco_single_descriptor_auc.csv", index=False)
# class-balance / descriptive table
D = R.groupby("challenge").agg(n=("hard", "size"), hard=("hard", "mean"), structures=("id", "nunique")); print(D)
print(R.groupby(["challenge", "region"]).hard.agg(["mean", "size"]).round(3))
print(R.groupby(["challenge", "gating"]).hard.agg(["mean", "size"]).round(3))
print(L.groupby("challenge")[["hard"]].agg(["mean", "size"]))
# F/G loop in CYP3A4: by named region
cy = R[R.challenge == "CYP3A4"]; print("CYP FG 205-220:", cy[(cy.resnum >= 205) & (cy.resnum <= 220)].hard.mean(), "rest", cy[(cy.resnum < 205) | (cy.resnum > 220)].hard.mean())

"""Stage 5: conformational states of F/G loop, B-C loop and key side chains across all CYP3A4 chains."""
import sys, json, pickle, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.metrics import silhouette_score
sys.dont_write_bytecode = True
PK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = pickle.load(open(PK, "rb")); obs = pd.read_csv(OUT / "ligand_observations.csv")
rng = np.random.default_rng(0)

# ---- chain-level class label (the active-site ligand with the smallest Fe distance) ----
lab = {}
for (p, c), g in obs.groupby(["pdb", "chain"]):
    act = g[g.site_class != "peripheral_site"]
    if len(act):
        a = act.sort_values("min_fe").iloc[0]
        lab[(p, c)] = dict(cls=a.site_class, chem=a.chem_class, code=a.code, periph=bool((g.site_class == "peripheral_site").any()), nact=len(act))
    else:
        lab[(p, c)] = dict(cls="peripheral_only", chem=g.iloc[0].chem_class, code=g.iloc[0].code, periph=True, nact=0)
for r in rows:
    lab.setdefault((r["pdb"], r["chain"]), dict(cls="apo", chem="none", code="", periph=False, nact=0))
CL = {(r["pdb"], r["chain"]): r for r in rows}
keys = list(CL)


def sc_atoms(r):
    d = collections.defaultdict(dict)
    for (c, rn, an, el), p in zip(r["prot_meta"], r["prot_f"]):
        d[c][an] = (rn, p)
    return d


SC = {k: sc_atoms(CL[k]) for k in keys}


def dihed(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1) * b1
    w = b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def chi(d, res, names):
    try:
        return dihed(*[d[res][n][1] for n in names])
    except KeyError:
        return np.nan


def term(d, res):
    a = d.get(res, {})
    rn = next(iter(a.values()))[0] if a else None

    def g(*ns):
        P = [a[n][1] for n in ns if n in a]
        return np.mean(P, 0) if len(P) == len(ns) else None
    if rn == "PHE": return g("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    if rn == "ARG": return g("CZ")
    if rn == "LEU": return g("CD1", "CD2")
    if rn == "SER": return g("OG")
    return None


def rot3(x):
    if np.isnan(x): return "?"
    return "g+" if 0 <= x < 120 else ("t" if (x >= 120 or x < -120) else "g-")


def rot_flip(x):  # Phe chi2 is 2-fold symmetric
    if np.isnan(x): return "?"
    y = (x + 90) % 180 - 90
    return "chi2~0" if abs(y) < 45 else "chi2~90"


KEYRES = {212: "ARG", 215: "PHE", 304: "PHE", 210: "LEU", 108: "PHE", 119: "SER", 106: "ARG"}
CHI = {"PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")], "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")], "SER": [("N", "CA", "CB", "OG")]}
THR = {212: 2.5, 106: 2.5, 215: 1.8, 304: 1.8, 108: 1.8, 210: 1.8, 119: 1.5}


def lbl(k):
    return lab[k]["cls"]


report, res_rows = {}, []
sc_states = {}


def assoc(states, label_by_key):
    """entry-level association: modal state and modal class per entry; Cramer's V; permutation p (4000)."""
    ent = collections.defaultdict(list)
    for k, s in states.items():
        if s is not None:
            ent[k[0]].append((s, label_by_key[k]))
    S = [collections.Counter(s for s, _ in v).most_common(1)[0][0] for v in ent.values()]
    C = [collections.Counter(c for _, c in v).most_common(1)[0][0] for v in ent.values()]
    cc = collections.Counter(C)
    keep = [i for i, c in enumerate(C) if cc[c] >= 4]
    S = np.array([S[i] for i in keep]); C = np.array([C[i] for i in keep])
    if len(set(S)) < 2 or len(set(C)) < 2:
        return dict(n_entries=int(len(S)), V=None, p=None)

    def V(S, C):
        t = pd.crosstab(S, C).values.astype(float)
        e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
        return float(np.sqrt(((t - e) ** 2 / e).sum() / (t.sum() * (min(t.shape) - 1))))
    v0 = V(S, C)
    null = np.array([V(S, rng.permutation(C)) for _ in range(4000)])
    return dict(n_entries=int(len(S)), V=v0, p=float((np.sum(null >= v0) + 1) / 4001), classes_tested=sorted(set(C)))


# ---- side chains ----
for res, rn in KEYRES.items():
    feats, ks, chis = [], [], {}
    for k in keys:
        d = SC[k]
        t = term(d, res)
        if t is None: continue
        feats.append(t); ks.append(k)
        chis[k] = (chi(d, res, CHI[rn][0]), chi(d, res, CHI[rn][1]) if len(CHI[rn]) > 1 else np.nan)
    X = np.array(feats)
    cl = fcluster(linkage(X, "average"), THR[res], "distance")
    cnt = collections.Counter(cl)
    order = sorted([c for c, n in cnt.items() if n >= 5], key=lambda c: -cnt[c])
    name = {c: f"S{i+1}" for i, c in enumerate(order)}
    st = {k: name.get(c, "minor") for k, c in zip(ks, cl)}
    for s in sorted(set(st.values())):
        m = [k for k in ks if st[k] == s]
        Xs = np.array([term(SC[k], res) for k in m])
        c1 = np.array([chis[k][0] for k in m]); c2 = np.array([chis[k][1] for k in m])
        res_rows.append(dict(element=f"{rn.title()}{res}", state=s, n_chains=len(m), n_entries=len({k[0] for k in m}),
                             centroid_heme_frame=np.round(Xs.mean(0), 2).tolist(), within_rms_A=float(np.sqrt(((Xs - Xs.mean(0)) ** 2).sum(1).mean())),
                             chi1_bins=dict(collections.Counter(rot3(x) for x in c1)),
                             chi2_bins=dict(collections.Counter((rot_flip(x) if rn == "PHE" else rot3(x)) for x in c2)),
                             classes=dict(collections.Counter(lbl(k) for k in m)), chem_classes=dict(collections.Counter(lab[k]["chem"] for k in m)),
                             example_entries=sorted({k[0] for k in m})[:6]))
    sc_states[f"{rn.title()}{res}"] = st
    report[f"{rn.title()}{res}"] = dict(kind="side_chain", linkage="average", threshold_A=THR[res], n_modelled=len(ks), n_not_modelled=len(keys) - len(ks),
                                       n_states_ge5=len(order), association_with_class=assoc(st, {k: lbl(k) for k in ks}))


# ---- loops ----
def loop_states(name, lo, hi, kmax=6):
    reslist = list(range(lo, hi + 1))
    feats, ks = [], []
    for k in keys:
        d = SC[k]
        if all(r in d and "CA" in d[r] for r in reslist):
            feats.append(np.concatenate([d[r]["CA"][1] for r in reslist])); ks.append(k)
    X = np.array(feats)
    Z = linkage(X, "ward")
    sil_by_k, best = {}, None
    for kk in range(2, kmax + 1):
        cl = fcluster(Z, kk, "maxclust")
        if len(set(cl)) < 2: continue
        s = float(silhouette_score(X, cl)); sil_by_k[kk] = round(s, 3)
        if min(collections.Counter(cl).values()) >= 5 and (best is None or s > best[0]): best = (s, kk, cl)
    if best is None: best = (float("nan"), 1, np.ones(len(ks), int))
    s, kk, cl = best
    cnt = collections.Counter(cl)
    nm = {c: f"{name}_L{i+1}" for i, (c, _) in enumerate(cnt.most_common())}
    st = {k: nm[c] for k, c in zip(ks, cl)}
    Xr = X.reshape(len(ks), len(reslist), 3)
    cents = {}
    for sname in sorted(set(st.values())):
        m = [i for i, k in enumerate(ks) if st[k] == sname]; kk_ = [ks[i] for i in m]
        cen = Xr[m].mean(0); cents[sname] = cen
        res_rows.append(dict(element=name, state=sname, n_chains=len(m), n_entries=len({k[0] for k in kk_}),
                             centroid_heme_frame=f"CA {lo}-{hi} mean shape in loop_state_centroids_{name}.npz",
                             within_rms_A=float(np.sqrt(((Xr[m] - cen) ** 2).sum(2).mean())),
                             classes=dict(collections.Counter(lbl(k) for k in kk_)), chem_classes=dict(collections.Counter(lab[k]["chem"] for k in kk_)),
                             periph_cobound=int(sum(lab[k]["periph"] for k in kk_)), example_entries=sorted({k[0] for k in kk_})[:6]))
    bd = {f"{a}-{b}": float(np.sqrt(((cents[a] - cents[b]) ** 2).sum(1).mean())) for a in sorted(cents) for b in sorted(cents) if a < b}
    mu = X.mean(0); U, S_, _ = np.linalg.svd(np.cov(X.T)); sd = np.sqrt(np.maximum(S_, 0))
    nullsil = []
    for _ in range(60):
        Y = mu + (rng.normal(size=X.shape) * sd) @ U.T
        Zy = linkage(Y, "ward"); b = -1.0
        for q in range(2, kmax + 1):
            c_ = fcluster(Zy, q, "maxclust")
            if len(set(c_)) < 2 or min(collections.Counter(c_).values()) < 5: continue
            b = max(b, silhouette_score(Y, c_))
        nullsil.append(b)
    report[name] = dict(kind="loop", residues=f"{lo}-{hi}", n_ordered=len(ks), n_disordered_or_missing=len(keys) - len(ks), chosen_k=kk,
                        silhouette=s, silhouette_by_k=sil_by_k, gaussian_null_best_silhouette_p95=float(np.percentile(nullsil, 95)),
                        between_state_rmsd_CA_A=bd, association_with_class=assoc(st, {k: lbl(k) for k in ks}))
    np.savez_compressed(OUT / f"loop_state_centroids_{name}.npz", **{sn: c.astype(np.float32) for sn, c in cents.items()}, residues=np.array(reslist))
    return st


stBC = loop_states("BC_loop_98_121", 98, 121)
stFG = loop_states("FG_loop_207_221", 207, 221)
tab = collections.defaultdict(lambda: [0, 0])
for k in keys: tab[lbl(k)][0 if k in stFG else 1] += 1
report["FG_order_by_class"] = {c: dict(ordered=a, disordered=b) for c, (a, b) in tab.items()}
tab2 = collections.defaultdict(lambda: [0, 0])
for k in keys: tab2[lab[k]["chem"]][0 if k in stFG else 1] += 1
report["FG_order_by_chemclass"] = {c: dict(ordered=a, disordered=b) for c, (a, b) in tab2.items()}
chain_tab = [dict(pdb=k[0], chain=k[1], res=CL[k]["res"], cls=lab[k]["cls"], chem=lab[k]["chem"], code=lab[k]["code"], periph_cobound=lab[k]["periph"],
                  BC_state=stBC.get(k, "NA"), FG_state=stFG.get(k, "disordered/missing"), **{n: sc_states[n].get(k, "not_modelled") for n in sc_states}) for k in keys]
pd.DataFrame(chain_tab).to_csv(OUT / "conformational_states_per_chain.csv", index=False)
pd.DataFrame(res_rows).to_json(OUT / "conformational_states.json", orient="records", indent=1)
json.dump(report, open(OUT / "conformational_states_summary.json", "w"), indent=1, default=str)
print(json.dumps(report, indent=1, default=str)[:9000])

"""Q2: is the crystal pose of WEAK binders informative or a soak artefact?  Exploratory, descriptive: per-tier summaries and effect sizes vs the potent tier with bootstrap CIs.
Needs potency_truth.py, potency_site.py, potency_tiers.py.  Writes potency_q2_features.csv, potency_q2_table.csv, potency_q2_corr.csv."""
from potency_common import *
from scipy.stats import spearmanr
D = pd.read_csv(OUT / "potency_master.csv").set_index("sid")
T = pd.read_csv(OUT / "potency_truth.csv").set_index("sid"); S = pd.read_csv(OUT / "potency_site.csv").set_index("sid")
G = pd.read_csv(OUT / "gt_survey.csv").set_index("sid"); C = pd.read_csv(OUT / "final_vs_oracle_ctx.csv").set_index("sid")
F = D[["tier", "population", "pEC50", "emax_pc", "series", "heavy", "final", "oracle13", "x_mean", "copy_rmsd"]].copy()
def both(col):
    a, b = T.get(f"A_{col}"), T.get(f"B_{col}"); return pd.concat([a, b], axis=1).mean(1)
F["res"] = T.res; F["rfree"] = T.rfree
for k in ("bfac_ratio", "lig_B", "pocket_B", "contacts_per_atom", "buried_frac", "lig_occ"): F[k] = both(k)
F["min_contact"] = pd.concat([T.A_min_contact, T.B_min_contact], axis=1).min(1)
F["lig_occ_min"] = pd.concat([T.A_lig_occ_min, T.B_lig_occ_min], axis=1).min(1)
F["partial_occ_or_altloc"] = ((pd.concat([T.A_n_occ_lt1, T.B_n_occ_lt1, T.A_n_altloc, T.B_n_altloc], axis=1).fillna(0)) > 0).any(axis=1).astype(float)
F["lattice_contact"] = ((G.sym_res_A.fillna(0) + G.sym_res_B.fillna(0)) > 0).astype(float)
F["two_copies"] = (T.have.fillna("").str.len() == 2).astype(float)
F["copy_disagree_gt2A"] = (F.copy_rmsd > 2).astype(float).where(F.copy_rmsd.notna())
F["copy_x_lt0.8"] = (F.x_mean < 0.8).astype(float).where(F.x_mean.notna())
F["main_site"] = C.main_site.astype(float)
for c in ("meand_potent", "cent_potent", "ov1_potent", "meand_moderate", "cent_moderate"): F[c] = S[c]
F["LE"] = F.pEC50 / F.heavy
hb = [f"hb{r}" for r in (285, 247, 407)]; hy = [f"hy{r}" for r in (299, 288, 306, 323)]
agree = []
for r in ANCHORS:
    for ty in ("hb", "hy"):
        if ty == "hb" and r not in (285, 247, 407): continue
        if ty == "hy" and r in (285, 247, 407): continue
        a, b = T.get(f"A_{ty}{r}"), T.get(f"B_{ty}{r}")
        anyc = pd.concat([a.astype(float), b.astype(float)], axis=1).max(1)
        F[f"{ty}{r}"] = anyc
        agree.append(((a == b).astype(float).where(a.notna() & b.notna() & (T.have.fillna("").str.len() == 2))).rename(f"{ty}{r}"))
F["n_anchor_hb"] = F[hb].sum(1, min_count=1); F["n_anchor_hy"] = F[hy].sum(1, min_count=1)
F["anchor_copy_agree"] = pd.concat(agree, axis=1).mean(1)
F["group"] = F.tier
F.loc[(F.tier == "no_record") & (F.population == "fragment"), "group"] = "fragment_no_record"
F.loc[(F.tier == "no_record") & (F.population != "fragment"), "group"] = "druglike_no_record"
F.to_csv(OUT / "potency_q2_features.csv")
metrics = ["res", "rfree", "bfac_ratio", "lig_B", "pocket_B", "lig_occ_min", "partial_occ_or_altloc", "lattice_contact", "contacts_per_atom", "min_contact", "buried_frac", "heavy",
           "two_copies", "copy_rmsd", "copy_disagree_gt2A", "x_mean", "copy_x_lt0.8", "anchor_copy_agree", "n_anchor_hb", "n_anchor_hy"] + hb + hy + \
          ["main_site", "meand_potent", "cent_potent", "ov1_potent", "LE"]
groups = ["potent", "moderate", "weak", "druglike_no_record", "fragment_no_record"]
rng = np.random.default_rng(1)
def effect(a, b, binary):
    a = np.asarray(a, float); a = a[~np.isnan(a)]; b = np.asarray(b, float); b = b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3: return (np.nan, np.nan, np.nan)
    def f(x, y):
        if binary: return x.mean() - y.mean()
        sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2)); return (x.mean() - y.mean()) / sp if sp > 0 else np.nan
    bs = [f(a[rng.integers(0, len(a), len(a))], b[rng.integers(0, len(b), len(b))]) for _ in range(2000)]
    return (f(a, b), np.nanpercentile(bs, 2.5), np.nanpercentile(bs, 97.5))
rows = []
for m in metrics:
    binary = set(F[m].dropna().unique()) <= {0.0, 1.0}
    r = dict(metric=m, kind="prop" if binary else "mean")
    for g in groups:
        x = F.loc[F.group == g, m].dropna(); r[g] = f"{x.mean():.3f}" + ("" if binary else f" (med {x.median():.2f})") + f" n={len(x)}"
    for g in groups[1:]:
        e = effect(F.loc[F.group == g, m], F.loc[F.group == "potent", m], binary)
        r[f"d_{g}_vs_potent"] = f"{e[0]:+.2f} [{e[1]:+.2f},{e[2]:+.2f}]"
    rows.append(r)
Q = pd.DataFrame(rows); Q.to_csv(OUT / "potency_q2_table.csv", index=False); pd.set_option("display.width", 250, "display.max_colwidth", 40); print(Q.to_string())
# correlations: pose score vs potency / ligand efficiency (ligands with a record)
cr = []
A = F[F.pEC50.notna()]
for name, df in (("all_with_record", A), ("potent", A[A.tier == "potent"]), ("moderate", A[A.tier == "moderate"]), ("weak", A[A.tier == "weak"])):
    for y in ("final", "oracle13"):
        for x in ("pEC50", "LE", "heavy", "buried_frac"):
            d = df[[x, y]].dropna()
            if len(d) < 8: continue
            rho = spearmanr(d[x], d[y]).statistic; bs = [spearmanr(*d.sample(len(d), replace=True, random_state=int(i)).values.T).statistic for i in range(500)]
            cr.append(dict(subset=name, n=len(d), x=x, y=y, rho=rho, lo=np.nanpercentile(bs, 2.5), hi=np.nanpercentile(bs, 97.5)))
pd.DataFrame(cr).to_csv(OUT / "potency_q2_corr.csv", index=False); print(pd.DataFrame(cr).round(3).to_string())

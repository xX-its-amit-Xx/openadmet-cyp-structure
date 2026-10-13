"""Q1c: where does the gap to 0.9 sit?  Per tier, for ligands with score s: shortfall = max(0, 0.9 - s), summed as a MEAN over ligands (so units are LDDT-PLI per ligand).
Sequential, non-overlapping split of the FINAL entry's shortfall (heuristic categories from FINDING 045's taxonomy; thresholds are 045's ad hoc ones, exploratory):
  1 selection        = min(oracle13,0.9) - min(final,0.9)               (a perfect selector over the existing 13-pose pool)
  2 pool shortfall   = max(0, 0.9 - oracle13), attributed by the BEST pool pose's geometry (pool_diag.csv), first matching rule:
        second site (ligand off the main site) > wrong place (centroid >4 A) > orientation (principal-axis angle >60) > pocket (>=1 ligand atom <2.2 A from the crystal's own protein) > other (conformer / partial shift)
Then two PARALLEL counterfactuals (not additive with the above): analog transfer (shortfall removed if the transfer oracle replaced the pool oracle) and the crystal reproducibility cap
(mean max(0, 0.9 - cross-copy LDDT) over ligands with two copies).   Reads potency_master.csv, potency_transfer_ligands.csv (variant C strict)."""
from potency_common import *
D = pd.read_csv(OUT / "potency_master.csv").set_index("sid"); C = pd.read_csv(OUT / "final_vs_oracle_ctx.csv").set_index("sid")
dg = pd.read_csv(OUT / "pool_diag.csv"); dg = dg[dg.error.isna()] if "error" in dg else dg
bd = D.reset_index()[["sid", "best_engine"]].merge(dg, left_on=["sid", "best_engine"], right_on=["sid", "model"], how="left").set_index("sid")
def cat(r):
    s = r.name
    if not C.loc[s, "main_site"]: return "second_site"
    if r.cent_disp != r.cent_disp: return "unknown"
    if r.cent_disp > 4: return "wrong_place"
    if r.axis_angle > 60: return "orientation"
    if r.clash_atoms >= 1: return "pocket_clash"
    return "other_shift_conformer"
D["pool_cat"] = bd.apply(cat, axis=1)
D["sel_part"] = np.minimum(D.oracle13, .9) - np.minimum(D.final, .9)
D["pool_part"] = np.maximum(0, .9 - D.oracle13); D["final_short"] = np.maximum(0, .9 - D.final)
TX = pd.read_csv(OUT / "potency_transfer_ligands.csv"); T = TX[(TX.variant == "C") & (TX.strict == True)].set_index("sid")
D["tmpl_or"] = T.tmpl_oracle; D["mcs_sel"] = T.mcs_sel; D["transferable"] = T.transferable
D["union"] = D[["oracle13", "tmpl_or"]].max(axis=1); D["pool_part_after_transfer"] = np.maximum(0, .9 - D.union)
D["cap_short"] = np.maximum(0, .9 - D.x_mean)
rows = []
for tr in TIERS + ["ALL"]:
    s = D if tr == "ALL" else D[D.tier == tr]
    r = dict(tier=tr, n=len(s), final_shortfall=s.final_short.mean(), selection=s.sel_part.mean(), pool_shortfall=s.pool_part.mean())
    for c in ("second_site", "wrong_place", "orientation", "pocket_clash", "other_shift_conformer"): r[c] = s.pool_part.where(s.pool_cat == c, 0).mean()
    r["n_" + "pool>=0.9"] = int((s.oracle13 >= .9).sum()); r["pool_shortfall_after_transfer"] = s.pool_part_after_transfer.mean(); r["transfer_closes"] = s.pool_part.mean() - s.pool_part_after_transfer.mean()
    r["xcopy_cap_shortfall(two-copy only)"] = s.cap_short.mean(); r["n_two_copy"] = int(s.x_mean.notna().sum())
    rows.append(r)
G = pd.DataFrame(rows); G.to_csv(OUT / "potency_gap.csv", index=False); pd.set_option("display.width", 250); print(G.round(3).T.to_string())
print(D[D.tier == "potent"].pool_cat.value_counts())
D[["tier", "final", "oracle13", "pool_cat", "sel_part", "pool_part", "tmpl_or", "union", "x_mean"]].to_csv(OUT / "potency_gap_ligands.csv")

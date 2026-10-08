"""Aggregate gate output: per rule x stratum hold rate vs rotation null; ranking."""
import numpy as np
import pandas as pd
from mcr_common import OUT

df = pd.read_csv(OUT / "gate_per_ligand_rule.csv")
nl = pd.read_csv(OUT / "gate_null_per_ligand.csv")
prim = df[df.primary & df.holds.notna()].copy()
prim["holds"] = prim.holds.astype(bool)
prim = prim.merge(nl, on=["id", "rule"], how="left")
print("primary-obs ligands:", prim.id.nunique(), " numbering check Ser119 ok:", df[df.primary].drop_duplicates("id").num_ok.mean().round(3))
rows = []
for scheme, col in (("stratum", "stratum"), ("crystal_cls", "crystal_cls")):
    groups = [(g, d) for g, d in prim.groupby(col)] + [("ALL", prim)]
    for g, d in groups:
        for rule, dd in d.groupby("rule"):
            n = dd.id.nunique()
            h = int(dd.holds.sum())
            rate = h / n
            nullc = dd.null_p.mean()
            nullfe = dd.null_fe.mean()
            if rule.startswith("G07"):
                null = nullfe
            elif rule.split("_")[0] in ("G03", "G05", "G10", "G13", "G14", "G14b", "G15", "G15a", "G15b", "G15c", "G15d", "G15e", "G16"):
                null = max(nullc, nullfe)      # conservative: the stricter of the two nulls
            else:
                null = nullc                   # Fe-distance rules: Fe-rotation null is degenerate by construction
            # all-observation sensitivity
            a = df[(df.rule == rule) & df.holds.notna()]
            if g != "ALL":
                a = a[a[col] == g]
            sens = a.holds.astype(bool).mean() if len(a) else np.nan
            rows.append(dict(scheme=scheme, group=g, rule=rule, n=n, n_holds=h, rate=round(rate, 3),
                             null=round(null, 3), null_centroidRot=round(nullc, 3), null_feRot=round(nullfe, 3), excess=round(rate - null, 3),
                             sharpness=round(1 - null, 3), prevalence_x_sharpness=round(rate * (1 - null), 3),
                             rate_all_obs=round(sens, 3), n_obs=len(a)))
res = pd.DataFrame(rows)
res.to_csv(OUT / "gate_summary.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 500, "display.max_colwidth", 60)
for scheme in ("stratum", "crystal_cls"):
    print("\n=====", scheme)
    r = res[res.scheme == scheme].sort_values(["group", "prevalence_x_sharpness"], ascending=[True, False])
    print(r.drop(columns=["scheme"]).to_string(index=False))

# hindrance split on S1 donor
d = df[df.primary & (df.rule == "G01_donor_N_at_Fe_1.9-2.6") & df.holds.notna()].copy()
d["hind"] = d.alpha_subst.apply(lambda x: "alpha_subst>=1" if x >= 1 else "unhindered")
print("\nG01 by alpha-substitution (all ligands w/ aromatic donor):")
print(d.groupby("hind").holds.agg(["sum", "count", "mean"]))
print(pd.crosstab([d.crystal_cls], d.holds))

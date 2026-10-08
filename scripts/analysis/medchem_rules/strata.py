"""Part B: classify the 87 validation + 20 anticipated test ligands into strata (2D only)."""
import pandas as pd
from mcr_common import *


def run():
    val = pd.read_csv(REPO / "data/processed/validation_ligands.csv")
    test = pd.read_csv(REPO / "data/external/TEST-BLINDED_structures.csv")
    rows = []
    for _, r in val.iterrows():
        d = describe(r.smiles)
        d.update(set="val", id=r.id, pdb=r.pdb, crystal_cls=r.cls, crystal_fe=r.fe)
        rows.append(d)
    for _, r in test.iterrows():
        d = describe(r.SMILES)
        d.update(set="test", id=r.Molecule_Name, pdb="", crystal_cls="", crystal_fe=float("nan"))
        rows.append(d)
    df = pd.DataFrame(rows)
    df["stratum"] = [classify(r) for r in df.to_dict("records")]
    df["chemotype"] = [chemotype(r) for r in df.to_dict("records")]
    df["pred_typeII"] = (df.donor_score >= 0.55) & df.has_arom_donor
    df["eff_typeII"] = df.donor_class == "unhindered"
    df.to_csv(OUT / "ligand_strata.csv", index=False)
    return df


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    df = run()
    print(pd.crosstab(df.stratum, df.set))
    for s in ("val", "test"):
        print(s, "pred TypeII (donor>=.55 aromatic):", df[df.set == s].pred_typeII.mean().round(3))
    v = df[df.set == "val"]
    print(pd.crosstab(v.pred_typeII, v.crystal_cls))
    print("hindrance-refined (alpha_subst==0):")
    print(pd.crosstab(v.eff_typeII, v.crystal_cls))
    print(pd.crosstab(v.donor_class, v.crystal_cls))
    print(pd.crosstab(df.donor_class, df.set))
    print("test eff_typeII:", df[df.set == "test"].eff_typeII.sum(), "of 20; val:", v.eff_typeII.sum(), "of", len(v))
    print(df[df.pred_typeII & (df.alpha_subst > 0)][["set", "id", "crystal_cls", "donor_pattern", "alpha_subst"]].to_string())
    print(pd.crosstab(df[df.set == "test"].stratum, df[df.set == "test"].chemotype))
    print(df[df.set == "test"][["id", "stratum", "chemotype", "donor_pattern", "donor_score", "donor_crowd", "mbi", "mw", "clogp"]].to_string())
    print(df.groupby("set")[["mw", "clogp", "tpsa", "heavy", "rotb"]].median())

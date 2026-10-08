"""Stage 8: does conformational state track LIGAND CLASS or CRYSTAL FORM?  Entry-level association (modal state/class per
entry) with (a) the plain permutation test and (b) a permutation that shuffles class labels only WITHIN space group,
which removes any form-class confounding. Also a within-I222-only test."""
import sys, json, collections
from pathlib import Path
import numpy as np, pandas as pd
sys.dont_write_bytecode = True
OUT = Path(sys.argv[1])
S = pd.read_csv(OUT / "conformational_states_per_chain_with_cells.csv")
rng = np.random.default_rng(7)
cols = [c for c in ["FG_state", "BC_state", "Arg212", "Phe215", "Phe304", "Leu210", "Phe108", "Ser119"] if c in S.columns]


def V(S_, C_):
    t = pd.crosstab(S_, C_).values.astype(float)
    e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
    return float(np.sqrt(((t - e) ** 2 / e).sum() / (t.sum() * (min(t.shape) - 1))))


def entry_table(df, col):
    g = df[df[col].notna() & ~df[col].isin(["not_modelled"])]
    rows = []
    for pdb, gg in g.groupby("pdb"):
        s = collections.Counter(gg[col]).most_common(1)[0][0]
        c = collections.Counter(gg.cls).most_common(1)[0][0]
        rows.append((pdb, s, c, gg.sg.iloc[0]))
    return pd.DataFrame(rows, columns=["pdb", "state", "cls", "sg"])


res = {}
for col in cols:
    for scope in ["all", "I 2 2 2 only"]:
        df = S if scope == "all" else S[S.sg == "I 2 2 2"]
        T = entry_table(df, col)
        cc = T.cls.value_counts(); T = T[T.cls.isin(cc[cc >= 4].index)]
        if T.state.nunique() < 2 or T.cls.nunique() < 2:
            res[f"{col}|{scope}"] = dict(n_entries=len(T), V=None); continue
        v0 = V(T.state, T.cls)
        null = [V(T.state, rng.permutation(T.cls.values)) for _ in range(3000)]
        p_plain = (np.sum(np.array(null) >= v0) + 1) / 3001
        # within-space-group shuffle
        nul2 = []
        for _ in range(3000):
            lab = T.cls.values.copy()
            for sg, idx in T.groupby("sg").indices.items(): lab[idx] = rng.permutation(lab[idx])
            nul2.append(V(T.state, lab))
        p_strat = (np.sum(np.array(nul2) >= v0) + 1) / 3001
        # form -> state association (how much does form alone explain state?)
        vf = V(T.state, T.sg) if T.sg.nunique() > 1 else None
        res[f"{col}|{scope}"] = dict(n_entries=int(len(T)), classes=sorted(T.cls.unique()), V_state_vs_class=v0, p_plain=float(p_plain),
                                    p_within_form_shuffle=float(p_strat), V_state_vs_spacegroup=vf, n_space_groups=int(T.sg.nunique()))
json.dump(res, open(OUT / "state_vs_class_vs_form.json", "w"), indent=1)
for k, v in res.items():
    print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in v.items() if a != "classes"})
# F/G order (ordered vs disordered) vs class within I222
I = S[S.sg == "I 2 2 2"].copy(); I["fg_ord"] = I.FG_state != "disordered/missing"
print(pd.crosstab(I.cls, I.fg_ord))
print(pd.crosstab(I.chem, I.fg_ord))
print(pd.crosstab(S.sg, S.cls))

"""Pre-registered cross-target physics pose-quality head (docs/PREREG_crosstarget_head.md).

Stages (all resumable):
    python scripts/crosstarget_head/run.py features   # per-pose physics + consensus table
    python scripts/crosstarget_head/run.py analyse    # arms A0-A3, null, CIs, results.json

Implementation choices where the prereg is silent (frozen BEFORE any result was seen):
  * Pool = protenix_v2 poses; consensus references = deduplicated esmfold2 poses of the same
    pair (exactly the FINDING 012 / score_p450_pool.cmd_validate setup, so A0 reproduces it).
    Pairs need >= 3 pool poses and >= 2 independent references.
  * Gain = selected LDDT-PLI minus the pair's mean over its pool poses; mean over pairs per
    target, then mean over targets.
  * All features are z-scored within pair; a pair where a feature is constant or undefined
    (e.g. no ligand N/O for hb_sat) gets z = 0 for that feature.
  * A1 = sum of fixed-sign z. A2 = pairwise logistic over all within-pair pose pairs whose
    LDDT-PLI differs (> 1e-6); each pair's comparisons are weighted 1/n_comparisons so each
    ligand-target pair counts once; objective = sum_pairs mean-loss + 1.0*||w||^2; leave-one-
    target-out. A3 = z(-xeng) + beta * z(head score) within pair; beta from a fixed grid, chosen
    on the TRAINING targets only (head fitted on those same training targets, in-sample), then
    applied to the held-out target. This is leave-one-target-out and uses no held-out label;
    it is NOT doubly nested (head scores on training targets are in-sample).
  * apolar_match: ligand C atoms with no protein neighbour within 4.5 A count as not matching.
  * Permutation null: 2,000 draws, physics rows permuted within pair, whole A1/A2/A3 pipeline
    re-run (same beta grid, same LOTO).
"""
from __future__ import annotations

import json
import multiprocessing as mp
import pickle
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts" / "structure"))

POSE_ROOT = Path("C:/Temp/p450_poses")
CACHE = Path("C:/Temp/ctp_cache")
OUT = REPO / "data" / "processed" / "crosstarget_head"
SCORED = REPO / "data" / "processed" / "p450_universe" / "p450_poses_scored.csv"
FEATS = ["hb_sat", "unsat_buried", "contact_density", "buried_frac", "apolar_match", "min_dist"]
SIGNS = np.array([+1, -1, +1, +1, +1, +1], float)
BETAS = np.array([0, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3], float)
N_NULL = 2000
N_BOOT = 10000


# ------------------------------------------------------------------ features
def physics(mo) -> dict:
    from scipy.spatial.distance import cdist

    prot = np.asarray(mo.prot_xyz, float)
    lig = np.asarray(mo.lig_xyz, float)
    pel = np.array([next((ch for ch in k[2] if ch.isalpha()), "C").upper() for k in mo.prot_key])
    lel = np.array([str(e).upper() for e in mo.lig_elem])
    heme_o = np.asarray(mo.heme_xyz, float)[
        np.array([str(e).upper() == "O" for e in mo.heme_elem], bool)] if len(mo.heme_xyz) else np.zeros((0, 3))
    D = cdist(lig, prot)
    n45 = (D < 4.5).sum(1)
    polar = np.isin(lel, ["N", "O"])
    prot_po = np.isin(pel, ["N", "O"])
    d_part = np.full(len(lig), np.inf)
    if prot_po.any():
        d_part = D[:, prot_po].min(1)
    if len(heme_o):
        d_part = np.minimum(d_part, cdist(lig, heme_o).min(1))
    has_partner = d_part <= 3.5
    if polar.any():
        hb_sat = float(has_partner[polar].mean())
        unsat = float(((n45 >= 10) & ~has_partner)[polar].sum() / polar.sum())
    else:
        hb_sat = unsat = np.nan
    contact = int((D < 4.5).any(0).sum())
    carbon = lel == "C"
    if carbon.any():
        ok = 0
        isCS = np.isin(pel, ["C", "S"])
        for i in np.where(carbon)[0]:
            nb = D[i] < 4.5
            if nb.any() and isCS[nb].mean() >= 0.7:
                ok += 1
        apolar = ok / carbon.sum()
    else:
        apolar = np.nan
    return {
        "hb_sat": hb_sat, "unsat_buried": unsat,
        "contact_density": contact / len(lig),
        "buried_frac": float((n45 >= 8).mean()),
        "apolar_match": apolar,
        "min_dist": float(np.clip(D.min(), 1.5, 3.0)),
    }


def do_pair(pair: str) -> dict:
    """Features + consensus for every protenix_v2 pose of one pair. Cached per pair."""
    from cypstruct import pose as P
    from cypstruct import xengine as X

    cf = CACHE / f"{pair}.pkl"
    if cf.exists():
        return pickle.loads(cf.read_bytes())
    res = {"pair": pair, "rows": [], "missing": 0, "n_refs": 0, "err": 0}
    d = POSE_ROOT / pair
    out: dict[int, object] = {}
    for f in sorted((d / "esmfold2").glob("*.cif")):
        m = re.match(r"(.+)__r(\d+)s(\d+)\.cif$", f.name)
        rep = int(m.group(2)) if m else 0
        if rep in out:
            continue
        try:
            v = X.in_heme_frame(P.load_structure(f))
        except Exception:
            continue
        if v is not None:
            out[rep] = v
    refs = X._dedupe(list(out.values()))
    res["n_refs"] = len(refs)
    poses = sorted((d / "protenix_v2").glob("*.cif"))
    for f in poses:
        try:
            mo = P.load_structure(f)
            v = X.in_heme_frame(mo)
            if v is None:
                res["err"] += 1
                continue
            row = {"pose": f"protenix_v2/{f.name}", "xeng": X.xeng_score(v, refs) if refs else np.nan}
            row.update(physics(mo))
            res["rows"].append(row)
        except Exception:
            res["err"] += 1
    CACHE.mkdir(parents=True, exist_ok=True)
    cf.write_bytes(pickle.dumps(res))
    return res


def cmd_features() -> dict:
    sc = pd.read_csv(SCORED)
    pool = sc[sc.engine == "protenix_v2"]
    # only pairs whose pose directory exists locally; count the rest
    pairs = sorted(pool.pair.unique())
    have = [p for p in pairs if (POSE_ROOT / p / "protenix_v2").exists()]
    print(f"{len(have)}/{len(pairs)} pairs have local protenix_v2 dirs", flush=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    with mp.Pool(12) as pl:
        results = []
        for i, r in enumerate(pl.imap_unordered(do_pair, have, chunksize=2)):
            results.append(r)
            if (i + 1) % 50 == 0:
                print(f"  {i+1}/{len(have)}", flush=True)
    rows = []
    for r in results:
        for x in r["rows"]:
            rows.append({"pair": r["pair"], "n_refs": r["n_refs"], **x})
    f = pd.DataFrame(rows)
    m = pool.merge(f, on=["pair", "pose"], how="left")
    n_missing_pool = int(m.xeng.isna().sum() + 0)
    m["has_file_feature"] = m.contact_density.notna()
    OUT.mkdir(parents=True, exist_ok=True)
    m.to_parquet(OUT / "features.parquet", index=False)
    info = {"pool_poses_in_csv": len(pool), "poses_with_features": int(m.has_file_feature.sum()),
            "poses_missing_or_failed": int((~m.has_file_feature).sum()),
            "pairs_local": len(have), "pairs_total": len(pairs)}
    (OUT / "features_info.json").write_text(json.dumps(info, indent=2))
    return info


# ------------------------------------------------------------------ analysis
def zrows(a: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """z-score along axis 1 within valid mask; undefined/constant -> 0. a: (P,K[,F])."""
    m = mask if a.ndim == 2 else mask[..., None]
    a = np.where(m & np.isfinite(a), a, np.nan)
    mu = np.nanmean(a, axis=1, keepdims=True)
    sd = np.nanstd(a, axis=1, ddof=1, keepdims=True)
    z = (a - mu) / np.where(sd > 1e-12, sd, np.nan)
    return np.where(np.isfinite(z) & m, z, 0.0)


class Data:
    def __init__(self, df: pd.DataFrame):
        df = df.sort_values(["pair", "pose"]).reset_index(drop=True)
        self.pairs = df.pair.unique()
        P = len(self.pairs)
        K = df.groupby("pair").size().max()
        idx = df.groupby("pair").cumcount().values
        pi = pd.Categorical(df.pair, categories=self.pairs).codes
        self.mask = np.zeros((P, K), bool)
        self.mask[pi, idx] = True
        self.L = np.zeros((P, K))
        self.L[pi, idx] = df.lddt_pli.values
        X = np.full((P, K), np.nan)
        X[pi, idx] = df.xeng.values
        F = np.full((P, K, len(FEATS)), np.nan)
        F[pi, idx] = df[FEATS].values
        self.Fraw = F
        self.Zc = zrows(-X, self.mask)                     # consensus: higher = better
        self.target = df.groupby("pair").target_key.first().loc[self.pairs].values
        self.coord = df.groupby("pair").coordinated.first().loc[self.pairs].values
        self.tcodes, self.tuniq = pd.factorize(self.target)
        self.nT = len(self.tuniq)
        n = self.mask.sum(1)
        self.mean = np.where(self.mask, self.L, 0).sum(1) / n
        self.range = np.where(self.mask, self.L, -9).max(1) - np.where(self.mask, self.L, 9).min(1)
        self.Zf = zrows(F, self.mask) * SIGNS            # sign-fixed within-pair z of features
        self.Zf_unsigned = zrows(F, self.mask)
        # comparison list for the pairwise head (indices into pair,i,j)
        self.build_cmp()

    def build_cmp(self):
        pi, ii, jj = [], [], []
        for p in range(len(self.pairs)):
            k = np.where(self.mask[p])[0]
            li = self.L[p, k]
            a, b = np.where(li[:, None] > li[None, :] + 1e-6)
            pi.append(np.full(len(a), p)); ii.append(k[a]); jj.append(k[b])
        self.cp = np.concatenate(pi); self.ci = np.concatenate(ii); self.cj = np.concatenate(jj)
        cnt = np.bincount(self.cp, minlength=len(self.pairs)).astype(float)
        self.cw = 1.0 / cnt[self.cp]
        self.ct = self.tcodes[self.cp]

    def gains(self, score: np.ndarray) -> np.ndarray:
        """Per-pair selected - mean, for a (P,K) score (higher=better); ties -> first."""
        s = np.where(self.mask, score, -np.inf)
        j = s.argmax(1)
        return self.L[np.arange(len(j)), j] - self.mean

    def per_target(self, g: np.ndarray) -> np.ndarray:
        return np.bincount(self.tcodes, weights=g, minlength=self.nT) / np.bincount(self.tcodes, minlength=self.nT)


def fit_w(D, w_cmp, lam=1.0, w0=None):
    """Newton for sum_c w_c softplus(-D_c.w) + lam*||w||^2."""
    w = np.zeros(D.shape[1]) if w0 is None else w0.copy()
    for _ in range(25):
        s = D @ w
        p = 1.0 / (1.0 + np.exp(np.clip(s, -50, 50)))     # sigma(-s)
        g = -(D * (w_cmp * p)[:, None]).sum(0) + 2 * lam * w
        h = (w_cmp * p * (1 - p))
        H = (D * h[:, None]).T @ D + 2 * lam * np.eye(len(w))
        step = np.linalg.solve(H, g)
        w = w - step
        if np.abs(step).max() < 1e-7:
            break
    return w


def run_arms(d: Data, Z: np.ndarray, want_beta=True):
    """Z = sign-fixed within-pair z features (P,K,F). Returns per-pair gains for A1,A2,A3 and betas."""
    # A1
    a1 = d.gains(Z.sum(2))
    # comparisons
    D = Z[d.cp, d.ci] - Z[d.cp, d.cj]
    a2 = np.zeros(len(d.pairs))
    a3 = np.zeros(len(d.pairs))
    betas = np.zeros(d.nT)
    W = []
    w_full = fit_w(D, d.cw)
    for t in range(d.nT):
        tr = d.ct != t
        w = fit_w(D[tr], d.cw[tr], w0=w_full)
        W.append(w)
        te_pairs = np.where(d.tcodes == t)[0]
        tr_pairs = np.where(d.tcodes != t)[0]
        head = zrows(Z @ w, d.mask)
        a2[te_pairs] = _g(d, head, te_pairs)
        if want_beta:
            best, bb = -9, 0.0
            for b in BETAS:
                gb = _g(d, d.Zc + b * head, tr_pairs).mean()
                if gb > best + 1e-12:
                    best, bb = gb, b
            betas[t] = bb
            a3[te_pairs] = _g(d, d.Zc + bb * head, te_pairs)
    return a1, a2, a3, betas, np.array(W)


def _g(d, score, sel):
    s = np.where(d.mask[sel], score[sel], -np.inf)
    j = s.argmax(1)
    return d.L[sel, j] - d.mean[sel]


def _null_worker(args):
    seed, = args
    d = _DG
    rng = np.random.default_rng(seed)
    Z = d.Zf.copy()
    for p in range(len(d.pairs)):
        k = np.where(d.mask[p])[0]
        Z[p, k] = Z[p, rng.permutation(k)]
    a1, a2, a3, _, _ = run_arms(d, Z)
    pt = d.per_target
    return pt(a1).mean(), pt(a2).mean(), pt(a3).mean()


_DG = None


def _init(d):
    global _DG
    _DG = d


def boot(vals_by_target: np.ndarray, rng, n=N_BOOT):
    T = len(vals_by_target)
    idx = rng.integers(0, T, size=(n, T))
    m = vals_by_target[idx].mean(1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def cmd_analyse() -> dict:
    df = pd.read_parquet(OUT / "features.parquet")
    n_all = len(df)
    df = df[df.has_file_feature & df.xeng.notna()]
    df = df[df.n_refs >= 2]
    df = df[df.groupby("pair").pose.transform("size") >= 3]
    d = Data(df)
    pt = d.per_target
    rng = np.random.default_rng(20261011)
    res = {"pool_poses_in_csv": n_all, "poses_used": len(df), "pairs": len(d.pairs), "targets": d.nT,
           "poses_per_pair": round(float(d.mask.sum(1).mean()), 2)}
    res["oracle_gain_over_random"] = round(float(pt(np.where(d.mask, d.L, -1).max(1) - d.mean).mean()), 4)
    a0 = d.gains(d.Zc)
    res["A0_pair_level_gain"] = round(float(a0.mean()), 4)
    a1, a2, a3, betas, W = run_arms(d, d.Zf)
    arms = {"A0": a0, "A1": a1, "A2": a2, "A3": a3}
    tv = {k: pt(v) for k, v in arms.items()}
    res["arms"] = {}
    for k, v in tv.items():
        lo, hi = boot(v, rng)
        res["arms"][k] = {"gain": round(float(v.mean()), 4), "ci95": [round(lo, 4), round(hi, 4)],
                          "pair_level_gain": round(float(arms[k].mean()), 4)}
    diff = tv["A3"] - tv["A0"]
    lo, hi = boot(diff, rng)
    res["A3_minus_A0"] = {"diff": round(float(diff.mean()), 4), "ci95": [round(lo, 4), round(hi, 4)]}
    for k in ("A1", "A2"):
        dd = tv[k] - tv["A0"]
        lo, hi = boot(dd, rng)
        res[f"{k}_minus_A0"] = {"diff": round(float(dd.mean()), 4), "ci95": [round(lo, 4), round(hi, 4)]}
    res["head_weights_mean"] = dict(zip(FEATS, np.round(W.mean(0), 4).tolist()))
    res["head_weights_sd_across_folds"] = dict(zip(FEATS, np.round(W.std(0), 4).tolist()))
    res["beta_chosen_counts"] = {str(b): int((betas == b).sum()) for b in BETAS}

    # permutation null
    nf = OUT / "null.npy"
    if nf.exists():
        null = np.load(nf)
    else:
        with mp.Pool(12, initializer=_init, initargs=(d,)) as pl:
            null = np.array(pl.map(_null_worker, [(s,) for s in range(N_NULL)], chunksize=10))
        np.save(nf, null)
    a0m = float(tv["A0"].mean())
    n1, n2, n3 = null[:, 0], null[:, 1], null[:, 2]
    p99 = lambda x: round(float(np.percentile(x, 99)), 4)
    res["null"] = {"draws": int(len(null)),
                   "A1_gain_p99": p99(n1), "A2_gain_p99": p99(n2),
                   "A3_minus_A0_p99": p99(n3 - a0m),
                   "A1_p": float((n1 >= tv["A1"].mean()).mean()),
                   "A2_p": float((n2 >= tv["A2"].mean()).mean()),
                   "A3_minus_A0_p": float((n3 - a0m >= diff.mean()).mean())}

    # decision rule (frozen)
    adds = (diff.mean() >= 0.010 and res["A3_minus_A0"]["ci95"][0] > 0
            and diff.mean() > res["null"]["A3_minus_A0_p99"])
    phys = (tv["A1"].mean() > res["null"]["A1_gain_p99"]) or (tv["A2"].mean() > res["null"]["A2_gain_p99"])
    res["verdict"] = {"ADDS": bool(adds), "PHYSICS_ALONE_HAS_SIGNAL": bool(phys),
                      "outcome": "ADDS" if adds else "NO ADDITION"}

    # per-feature within-pair Spearman (clustered over targets)
    from scipy import stats
    sp = {}
    for fi, f in enumerate(FEATS):
        per_pair = np.full(len(d.pairs), np.nan)
        for p in range(len(d.pairs)):
            k = np.where(d.mask[p])[0]
            x = d.Fraw[p, k, fi]
            if np.isfinite(x).all() and np.ptp(x) > 0 and np.ptp(d.L[p, k]) > 0:
                per_pair[p] = stats.spearmanr(x, d.L[p, k]).statistic
        tmean = pd.Series(per_pair).groupby(d.tcodes).mean().dropna().values
        lo, hi = boot(tmean, rng)
        sp[f] = {"rho_raw": round(float(tmean.mean()), 4), "ci95": [round(lo, 4), round(hi, 4)],
                 "expected_sign": int(SIGNS[fi]), "targets": int(len(tmean)),
                 "pairs_defined": int(np.isfinite(per_pair).sum())}
    # consensus rho for reference (xeng lower better => raw rho negative expected)
    res["per_feature_spearman"] = sp

    # not-decisive splits
    def split(mask_pairs, name):
        out = {}
        for k, a in arms.items():
            ts = pd.Series(a[mask_pairs]).groupby(d.tcodes[mask_pairs]).mean()
            out[k] = round(float(ts.mean()), 4)
        out["pairs"] = int(mask_pairs.sum()); out["targets"] = int(len(np.unique(d.tcodes[mask_pairs])))
        res.setdefault("splits", {})[name] = out
    c = d.coord.astype(bool)
    split(c, "coordinating"); split(~c, "non_coordinating")
    med = np.median(d.range)
    split(d.range > med, "wide_pool_spread"); split(d.range <= med, "narrow_pool_spread")

    # A0 reproduction against the shipped cmd_validate on the same files
    try:
        import score_p450_pool as S
        S.POSES = POSE_ROOT
        v = S.cmd_validate(n_null=300)
        res["A0_vs_cmd_validate"] = {k: v.get(k) for k in
                                     ("pairs", "proteins", "poses", "random", "selected", "gain", "within_pair_rho")}
    except Exception as exc:  # noqa
        res["A0_vs_cmd_validate"] = {"error": repr(exc)}
    (OUT / "results.json").write_text(json.dumps(res, indent=2))
    return res


if __name__ == "__main__":
    if sys.argv[1] == "features":
        print(json.dumps(cmd_features(), indent=2))
    else:
        print(json.dumps(cmd_analyse(), indent=2))

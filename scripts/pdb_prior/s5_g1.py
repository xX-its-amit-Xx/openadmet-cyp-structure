"""G1 hand-the-answer (pose).  python s5_g1.py <work_dir>   (Explorer)
Query sets: <W>/q_pxr (184 PXR crystals), <W>/q_cyp (87 CYP3A4 crystals).  Variants:
  fam   = family-excluded index (DECISIVE): PXR -> drop entries flagged nuclear receptor; CYP -> drop P450 entries,
          plus, per CYP query, drop sites carrying the query ligand's CCD code (rebuild only when it fires)
  strict= fam + drop every entry deposited within +-3 y of the query (PXR query year 2025; CYP by its own PDB year)
Statistic: percentile of the crystal pose among its non-clashing decoys (ties 0.5), median over ligands with >=1 decoy."""
import sys, json, time
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from prior import *

W = Path(sys.argv[1]); OUT = W / "results"; OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(SEED)
t0 = time.time()
rec, st = load_records(W)
st = attach_flags(st, W)
print("records", len(rec["site"]), "sites", len(st), "clusters", st.cluster.nunique(), flush=True)
sw = st.w.values.astype(np.float32)
comp = dict(sites=len(st), entries=int(st.pdb.nunique()), records=int(len(rec["site"])), clusters=int(st.cluster.nunique()),
            fam_nr_sites=int(st.fam_nr.sum()), fam_p450_sites=int(st.fam_p450.sum()))
json.dump(comp, open(OUT / "index_size.json", "w"), indent=1)


def load_q(d):
    info = pd.read_csv(d / "info.csv")
    Q = {}
    for lid in info.lid:
        z = np.load(d / f"{lid}.npz")
        Q[lid] = {k: z[k] for k in z.files}
    return info, Q


def stack(Q, ids):
    P_, A_, Rt_, Rb_, K_, L_, off, spans = [], [], [], [], [], [], 0, {}
    for lid in ids:
        q = Q[lid]; n = len(q["kinds"])
        P_.append(q["pose"].astype(np.int64) + off); A_.append(q["A"]); Rt_.append(q["Rt"]); Rb_.append(q["Rb"])
        K_.append(q["K"]); L_.append(q["L"]); spans[lid] = (off, n); off += n
    return (np.concatenate(P_), np.concatenate(A_), np.concatenate(Rt_), np.concatenate(Rb_), np.concatenate(K_),
            np.concatenate(L_)), spans, off


def percentiles(scores_all, spans, ids):
    out = {}
    for lid in ids:
        off, n = spans[lid]
        s = scores_all[off:off + n]
        out[lid] = pct(s[0], s[1:]) if n > 1 else np.nan
    return out


def full_scores(T, pr, nposes, rt_map=None):
    up, sc = pose_scores(T, *pr, rt_map=rt_map)
    full = np.full(nposes, FLOOR, np.float64)
    full[up] = sc
    return full


def baseline_pct(Q, ids):
    out = {}
    for lid in ids:
        q = Q[lid]; nc = q["nc"].astype(float); bu = q["bur"].astype(float)
        z = lambda x: (x - x.mean()) / x.std() if x.std() > 0 else x * 0
        s = z(nc) + z(bu)
        out[lid] = pct(s[0], s[1:]) if len(s) > 1 else np.nan
    return out


def boot_median(v, n=2000):
    v = np.asarray([x for x in v if x == x]); r = np.random.default_rng(1)
    m = [np.median(r.choice(v, len(v))) for _ in range(n)]
    return float(np.median(v)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


res = {}
# permute the 19 non-Gly labels among themselves (Gly fixed): build proper maps
nonG = np.array([i for i in range(NAA) if i != GLY])
perms = []
for _ in range(500):
    m = np.arange(NAA); m[nonG] = nonG[rng.permutation(len(nonG))]; perms.append(m)

for name, qdir, famcol in (("PXR", W / "q_pxr", "fam_nr"), ("CYP3A4", W / "q_cyp", "fam_p450")):
    info, Q = load_q(qdir)
    ids = list(info.lid)
    pr, spans, nposes = stack(Q, ids)
    ndec = {lid: len(Q[lid]["kinds"]) - 1 for lid in ids}
    usable = [l for l in ids if ndec[l] >= 1]
    base = baseline_pct(Q, ids)
    sitemask = ~st[famcol].values
    T, N = build_T(rec, sw, sitemask)
    print(name, "T built", round(time.time() - t0), "s; sites in index", int(sitemask.sum()), flush=True)
    # per-ligand code exclusion (CYP only) and strict years
    codes = dict(zip(info.lid, info.code)); years = dict(zip(info.lid, info.year))
    per = pd.DataFrame({"lid": ids, "ndec": [ndec[l] for l in ids], "base_pct": [base[l] for l in ids]})
    sc_fam = full_scores(T, pr, nposes)
    # ligand-code exclusion: rows whose query code appears in the index get their own rebuilt T
    fired = {}
    if name == "CYP3A4":
        for lid in ids:
            n_hit = int((sitemask & (st.code.values == codes[lid])).sum())
            if n_hit:
                fired[lid] = n_hit
        for lid in fired:
            m2 = sitemask & (st.code.values != codes[lid])
            T2, _ = build_T(rec, sw, m2)
            o, n = spans[lid]
            sub = (pr[0] >= o) & (pr[0] < o + n)
            up, sc = pose_scores(T2, *(a[sub] for a in pr))
            sc_fam[up] = sc
            del T2
    pc = percentiles(sc_fam, spans, ids)
    per["prior_pct_fam"] = [pc[l] for l in ids]
    # strict: group queries by exclusion window
    if name == "PXR":
        groups = {2025: ids}
    else:
        groups = {}
        for lid in ids: groups.setdefault(int(years[lid]), []).append(lid)
    sc_strict = np.full(nposes, FLOOR)
    for y, g in groups.items():
        m3 = sitemask & ~((st.year.values >= y - 3) & (st.year.values <= y + 3))
        T3, _ = build_T(rec, sw, m3)
        for lid in g:
            o, n = spans[lid]
            sub = (pr[0] >= o) & (pr[0] < o + n)
            m4 = m3
            up, sc = pose_scores(T3, *(a[sub] for a in pr))
            sc_strict[up] = sc
        del T3
        print(name, "strict year", y, "done", round(time.time() - t0), "s", flush=True)
    ps = percentiles(sc_strict, spans, ids)
    per["prior_pct_strict"] = [ps[l] for l in ids]
    # permuted-label null on the family-excluded index (code-exclusion ignored: negligible, rebuild not worth 500x)
    nullmed = []
    for pm in perms:
        s = full_scores(T, pr, nposes, rt_map=pm)
        pcs = percentiles(s, spans, usable)
        nullmed.append(np.nanmedian(list(pcs.values())))
    nullmed = np.array(nullmed)
    use = per[per.ndec >= 1]
    res[name] = dict(
        n_ligands=len(ids), n_usable=len(use), n_zero_decoys=int((per.ndec == 0).sum()), fired_code_exclusions=len(fired),
        decoys_median=float(use.ndec.median()), decoys_lt10=int((use.ndec < 10).sum()),
        prior_fam=boot_median(use.prior_pct_fam), prior_strict=boot_median(use.prior_pct_strict),
        baseline=boot_median(use.base_pct),
        diff_fam_minus_base=float(np.median(use.prior_pct_fam) - np.median(use.base_pct)),
        diff_paired_median=float(np.median(use.prior_pct_fam - use.base_pct)),
        null_median_mean=float(nullmed.mean()), null_p99=float(np.percentile(nullmed, 99)), null_max=float(nullmed.max()),
        sens_ge10=dict(n=int((use.ndec >= 10).sum()), prior_fam=float(np.median(use[use.ndec >= 10].prior_pct_fam)),
                       baseline=float(np.median(use[use.ndec >= 10].base_pct))),
        frac_gt_half=float((use.prior_pct_fam > 0.5).mean()))
    per.to_csv(OUT / f"g1_{name}_per_ligand.csv", index=False)
    np.save(OUT / f"g1_{name}_null.npy", nullmed)
    print(name, json.dumps(res[name], indent=1), flush=True)
    del T

thr = {"PXR": 0.80, "CYP3A4": 0.70}
ok = True
for n in ("PXR", "CYP3A4"):
    r = res[n]
    r["pass_threshold"] = bool(r["prior_fam"][0] >= thr[n])
    r["pass_null"] = bool(r["prior_fam"][0] > r["null_p99"])
    r["pass_baseline"] = bool(r["diff_fam_minus_base"] >= 0.05)
    r["pass"] = r["pass_threshold"] and r["pass_null"] and r["pass_baseline"]
    ok = ok and r["pass"]
res["G1_pass"] = bool(ok)
json.dump(res, open(OUT / "g1.json", "w"), indent=1)
print("G1 PASS" if ok else "G1 FAIL", round(time.time() - t0), "s")

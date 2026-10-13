"""Generate the PXR potency post-mortem page (single self-contained HTML).

Every number on the page is read from a repo artifact at build time rather than typed:

    data/processed/pxr_post/viewer/{tiers.json, structures.json, exemplar_rule.md}
    data/processed/pxr_post/potency_{belief,tier_summary,gap,q2_table,q2_corr,engine_by_tier,master}.csv

If the page and the repo disagree, the repo wins and this script is the bug. A handful of
headline figures are cross-checked against the prose of docs/FINDING_050 before writing;
the build fails if they drift.

    python scripts/viz/build_pxr_page.py            # writes <site>/pxr.html
    python scripts/viz/build_pxr_page.py --out X    # write elsewhere (used for testing)

Only the 3Dmol CDN script is loaded from outside; everything else is inline.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
POST = REPO / "data" / "processed" / "pxr_post"
VIEW = POST / "viewer"
FINDING = REPO / "docs" / "FINDING_050_pxr_potency_ceiling.md"
SITE = Path(r"D:\Users\ashenoy00000\.windsurf\OpenADMET-cyp-challenge\site")
OUT = SITE / "pxr.html"
TEMPLATE = Path(__file__).with_name("pxr_template.html")

TIERS = ["potent", "moderate", "weak", "no_record", "ALL"]


def clean(o):
    """NaN / inf are not JSON; the viewer data carries a few. Map to null."""
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else o
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [clean(v) for v in o]
    return o


def read_csv(name: str) -> list[dict]:
    with open(POST / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def num(s):
    try:
        v = float(s)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def build_data() -> dict:
    tiers = clean(json.loads((VIEW / "tiers.json").read_text(encoding="utf-8")))
    structs = clean(json.loads((VIEW / "structures.json").read_text(encoding="utf-8")))
    rule = (VIEW / "exemplar_rule.md").read_text(encoding="utf-8")

    # Emax is in the master table but not in tiers.json; join it by ligand id.
    emax = {r["sid"]: num(r.get("emax_pc")) for r in read_csv("potency_master.csv")}
    for r in tiers:
        r["emax_pc"] = emax.get(r["sid"])

    belief: dict = {}
    for r in read_csv("potency_belief.csv"):
        belief.setdefault(r["tier"], {})[r["quantity"]] = {
            "v": num(r["value"]), "lo": num(r["lo"]), "hi": num(r["hi"]), "n": int(r["n"])}

    ts = {r["tier"]: r for r in read_csv("potency_tier_summary.csv")}  # keyed by row label 'tier'
    n_by_tier = {t: int(ts["n"][t]) for t in TIERS}

    gap = {r["tier"]: {k: (num(v) if k != "tier" else v) for k, v in r.items()}
           for r in read_csv("potency_gap.csv")}

    q2 = {r["metric"]: r for r in read_csv("potency_q2_table.csv")}
    q2keys = ["main_site", "two_copies", "x_mean", "copy_disagree_gt2A", "bfac_ratio", "buried_frac",
              "hb285", "hy288", "hy299", "hy306", "hy323", "heavy"]
    q2rows = [{k: q2[m][k] for k in ("metric", "potent", "moderate", "weak", "fragment_no_record",
                                     "d_weak_vs_potent", "d_fragment_no_record_vs_potent")}
              for m in q2keys]
    corr = [{k: (num(v) if k in ("rho", "lo", "hi", "n") else v) for k, v in r.items()}
            for r in read_csv("potency_q2_corr.csv")]
    eng = [{"tier": r["tier"], "engine": r["engine"], "n": int(r["n"]),
            "mean": num(r["mean"]), "ge0_9": num(r["ge0_9"])}
           for r in read_csv("potency_engine_by_tier.csv")]

    data = {"tiers": tiers, "structs": structs, "rule": rule, "belief": belief,
            "nByTier": n_by_tier, "gap": gap, "q2": q2rows, "corr": corr, "eng": eng}
    return data


def check_against_finding(data: dict) -> None:
    """Fail the build if headline numbers drift from the FINDING 050 prose."""
    md = FINDING.read_text(encoding="utf-8")
    b = data["belief"]["potent"]

    def fmt(q, ci=True):
        x = b[q]
        return f"{x['v']:.3f} [{x['lo']:.3f},{x['hi']:.3f}]" if ci else f"{x['v']:.3f}"

    expect = {
        "final": fmt("final (submitted) mean"),
        "oracle": fmt("13-model pool oracle mean"),
        "repro": fmt("crystal-copy reproducibility ceiling, mean LDDT-PLI of A->B and B->A (two-copy ligands)"),
        "tx3": fmt("transfer variant C: best-of-top-3-templates mean (truth-oracle)"),
        "union": fmt("transfer variant C: union(pool oracle, best-template) mean"),
    }
    for k, s in expect.items():
        assert s in md, f"FINDING 050 no longer contains {k} = {s!r}; the page would disagree with the repo"
    g = data["gap"]["potent"]
    for key, txt in (("selection", "0.082"), ("pocket_clash", "0.092"),
                     ("other_shift_conformer", "0.067"), ("orientation", "0.027")):
        assert f"{g[key]:.3f}" == txt and txt in md, f"gap {key}: csv {g[key]:.4f} vs finding {txt}"
    assert f"{g['final_shortfall']:.3f}" == "0.268" and "0.268" in md
    t = data["tiers"]
    assert len(t) == 184 and len(data["structs"]) == 16
    pot = [r for r in t if r["tier"] == "potent"]
    assert len(pot) == 29 and abs(sum(r["final"] for r in pot) / 29 - b["final (submitted) mean"]["v"]) < 1e-3
    print("  cross-check vs FINDING 050: OK")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT))
    out = Path(ap.parse_args().out)
    data = build_data()
    check_against_finding(data)
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
    payload = payload.replace("</", "<\\/")
    tpl = TEMPLATE.read_text(encoding="utf-8")
    assert "/*__DATA__*/" in tpl
    html = tpl.replace("/*__DATA__*/null", payload)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html, encoding="utf-8")
    print(f"wrote {out}  ({out.stat().st_size / 1024:.0f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

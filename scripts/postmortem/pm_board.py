"""Pull the FINAL leaderboard's per-compound LDDT-PLI for every entrant from the public Space's head-to-head tab
(openadmet/cyp-challenge, /run_comparison). Public UI, no credentials. Output: D:/cyp_scratch/pm/board_percompound.csv
(entrant rank/name, compound, LDDT-PLI) + summary mean/SD text. Scores only: the Space exposes NO other team's poses."""
import json, base64, re, sys
import numpy as np, pandas as pd
from gradio_client import Client
def dec(a):
    if isinstance(a, dict) and "bdata" in a:
        return np.frombuffer(base64.b64decode(a["bdata"]), dtype=np.dtype(a["dtype"])).tolist()
    return a
c = Client("https://openadmet-cyp-challenge.hf.space", verbose=False)
choices = json.load(open("D:/cyp_scratch/pm/space/h2h_choices.json"))
rows, summ = [], []
for label, rk in choices:
    other = "1" if rk != "1" else "2"
    res = c.predict("structure", rk, other, api_name="/run_comparison")
    p = json.loads(res[19]["value"]["plot"])
    txt = re.sub("<[^>]+>", " ", res[2]); txt = re.sub(r"\s+", " ", txt)
    for t in p["data"]:
        nm = t["name"]; ys = dec(t["y"]); xs = dec(t["x"]); cd = dec(t["customdata"])
        for x, y, cdd in zip(xs, ys, cd):
            rows.append(dict(bar_name=nm, compound=cdd[0] if isinstance(cdd, list) else x, live=cdd[1] if isinstance(cdd, list) else "", lddt_pli=y, rank_asked=rk))
    summ.append((rk, txt[:200])); print(rk, txt[:140], flush=True)
pd.DataFrame(rows).to_csv("D:/cyp_scratch/pm/board_percompound_raw.csv", index=False)
json.dump(summ, open("D:/cyp_scratch/pm/board_summary.json", "w"))

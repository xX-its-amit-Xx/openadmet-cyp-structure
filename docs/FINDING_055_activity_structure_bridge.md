# FINDING 055 - activity-structure bridge (T9): NOT TESTABLE, only 3 of the 87 validation ligands appear in the public activity training data (G0 FAIL)

Pre-registered as T9 in `docs/PREREG_inductive_bias_sweep.md` (gates frozen before the run). Code `scripts/sweep/t9_bridge.py`; tables `data/processed/sweep/t9_summary.json`, `t9_matched_ligands.csv`.

## Status
**G0 FAILED: 3 matched ligands (rule needed >= 30).** By the frozen rule T9 stops. **This is data absence, not a negative result:** no Spearman or partial correlation was computed, since with n = 3 any statistic is meaningless and computing one would invite selection. No claim is made about whether potency relates to pose quality.

## Method as run
- Sibling repo opened read-only (`OpenADMET-cyp-challenge/data/raw`): only the four TRAIN files (inhibition 4,905 rows; TDI 6,145; single-concentration 17,504; Emax 6,146). The blinded test CSV was not opened and none of the 20 test ligands was examined. Nothing in the sibling repo was modified.
- Keys: RDKit cleanup, largest fragment, uncharge, then InChIKey. Pass 1 full InChIKey (stereo kept); pass 2 stereo removed before InChIKey.

## Match counts (87 validation ligands)
| pass | inhibition | TDI | single-conc | Emax | any file |
|---|---|---|---|---|---|
| full InChIKey | 3 | 3 | 3 | 3 | **3** |
| stereo ignored | 3 | 3 | 3 | 3 | **3** |

Ignoring stereo added nothing. A check with an unstandardised 14-character connectivity key gave the same three ligands. Matched: A1CIW (Type I), MYT (metyrapone, Type II), RIT (ritonavir, Type II). Of these only the inhibition and TDI files carry CYP3A4 values for 2 to 3 of them; no test was attempted.

## Interpretation
The validation set is deposited PDB ligands (mostly drugs and natural products with CYP3A4 crystals); the activity training set is the OCNT screening library. They are almost disjoint chemical spaces, so the bridge has too little overlap to carry a correlation. The prereg's proposed REGIME FLAG (budget allocation by potency) is therefore unsupported and also unrefuted. Pool columns (oracle, selected, mean) were prepared but not correlated.

## Caveats
- Matching is exact structure identity only; no near-analogue transfer was attempted (it would be a different, post-hoc question and would not test the same hypothesis).
- The 15 test ligands that appear in the activity training set were deliberately not looked at, as the prereg requires.

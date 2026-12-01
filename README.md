# Beyond BSA: mechanistic model of ion trapping and tumor perfusion

Code and an interactive page that accompany the manuscript *Beyond BSA: A Four-Dimensional Framework for Chemotherapy Selection and Delivery in Advanced Cancer* (K. O. Alfarouk).

> **Research illustration only. Not for clinical use.** The model has not been validated in patients. Never use it to calculate or adjust the dose of any patient.

## Contents

| File | Purpose |
|---|---|
| `index.html` | Interactive page (runs in the browser, no data collected) |
| `model.py` | Python code that reproduces every number and figure in the paper |
| `tests.py` | 16 automated tests (run `python tests.py`) |
| `results.json` | Output of `model.py` (fixed random seed 20261130) |
| `figures/` | Figures produced by `model.py` |
| `CITATION.cff` | Citation metadata |

## Run the code

```bash
pip install -r requirements.txt
python model.py
```

This rewrites `results.json` and the two figures. It needs NumPy 2.0 or later and Matplotlib 3.10 or later.

## Test the code

```bash
python tests.py
```

The tests check the model against independent calculations: ionization fractions worked out from first principles, numerical integration of the perfusion model, the published pKa example, the doxorubicin uptake and Gerweck 2006 data, reproducibility of the simulation, and that the committed `results.json` matches a fresh run.

## What the model does

1. **Body-size drift:** BSA at 0–25% weight loss (Du Bois and Mosteller formulas).
2. **Ion trapping:** Henderson–Hasselbalch partitioning of weak bases and weak acids across the cell membrane, as an exposure factor f_pH relative to pHe 7.4 and pHi 7.2.
3. **Perfusion:** exponential fall in drug concentration from a vessel (half-distance 40–50 µm for doxorubicin) averaged over a Krogh cylinder, as an exposure factor f_perf.
4. **Monte Carlo:** 100,000 random tumors give the dose multiplier M = 1 / (f_pH × f_perf) needed to restore reference exposure.

Known limits: the model failed for 5-fluorouracil, overestimated the chlorambucil effect, applies doxorubicin penetration data to every drug, and omits transporters, binding and interstitial pressure. See the manuscript for details.

## Interactive page

Open `index.html` in a browser, or publish it with GitHub Pages (Settings, Pages, deploy from the main branch, root folder). The page uses its own random generator, so its Monte Carlo values differ slightly from `results.json`.

## Citation

See `CITATION.cff`. After archiving a release on Zenodo, add the DOI here and in the manuscript's Code availability statement.

## Licence

MIT (see `LICENSE`).

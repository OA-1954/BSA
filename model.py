"""Beyond BSA: mechanistic model of ion trapping and tumor perfusion.

Reproduces every number and figure in the manuscript. Research illustration only;
not for clinical use or for calculating any patient's dose.

Run:   python model.py      (needs numpy>=2.0, scipy, matplotlib>=3.10)
Test:  python tests.py
Writes results.json and figures/fig_model.png, figures/fig_mc.png.
All parameters come from published studies cited in the manuscript.
"""
import json
import os

import numpy as np
from scipy.stats import spearmanr

# ---------------------------------------------------------------- constants
RV = 5.0                       # vessel radius (um)
REF_PHE, REF_PHI = 7.4, 7.2    # reference (normal-tissue) pH values
REF_RK, REF_LH = 50.0, 45.0    # reference tissue radius and half-distance (um)
SEED, N_DRAWS = 20261130, 100_000

# name: (kind 'b' weak base / 'a' weak acid, pKa, pKa range or None)
DRUGS = {
    "Doxorubicin":    ("b", 8.30, None),
    "Daunorubicin":   ("b", 8.30, None),
    "Mitoxantrone":   ("b", 7.9, (7.6, 8.2)),
    "Epirubicin":     ("b", 8.1, None),
    "Chlorambucil":   ("a", 5.8, None),
    "5-Fluorouracil": ("a", 7.6, None),
}

# Published MCF-7 data (Mahoney 2003, as summarized by Wojtkowiak 2011)
MCF7_PHI = {7.4: 7.2, 6.8: 7.05}
OBS_DOX_UPTAKE = (168.0, 65.0)                 # pmol/mg protein at pHe 7.4, 6.8
OBS_LD50 = {                                   # LD50 at pHe 6.8, at pHe 7.4
    "Doxorubicin": (312.0, 176.0), "Daunorubicin": (384.0, 158.0),
    "Mitoxantrone": (703.0, 262.0), "Chlorambucil": (14.3, 22.0),
    "5-Fluorouracil": (29.0, 27.0),
}


# --------------------------------------------------------------------- BSA
def bsa_dubois(w, h):
    return 0.007184 * w ** 0.425 * h ** 0.725


def bsa_mosteller(w, h):
    return np.sqrt(w * h / 3600.0)


# ----------------------------------------------------------- ion trapping
def ratio_base(pka, phe, phi):
    """Total intracellular / total extracellular weak base at equal neutral level."""
    return (1 + 10 ** (pka - phi)) / (1 + 10 ** (pka - phe))


def ratio_acid(pka, phe, phi):
    """Same for a weak acid."""
    return (1 + 10 ** (phi - pka)) / (1 + 10 ** (phe - pka))


def ratio(drug, phe, phi, pka=None):
    kind, p0, _ = DRUGS[drug]
    p = p0 if pka is None else pka
    return ratio_base(p, phe, phi) if kind == "b" else ratio_acid(p, phe, phi)


def f_ph(drug, phe, phi, pka=None):
    """pH exposure factor relative to the reference pH gradient."""
    return ratio(drug, phe, phi, pka) / ratio(drug, REF_PHE, REF_PHI, pka)


# -------------------------------------------------------------- perfusion
def mean_exposure(rk, lh, rv=RV):
    """Area-weighted mean of exp[-ln2 (r - rv)/lh] over a Krogh cylinder rv..rk.

    Closed form of  integral_rv^rk exp(-k(r-rv)) * 2r/(rk^2-rv^2) dr,  k = ln2/lh.
    """
    k = np.log(2.0) / lh
    rk = np.asarray(rk, dtype=float)
    return 2.0 / (rk ** 2 - rv ** 2) * (
        (rv / k + 1 / k ** 2) - np.exp(-k * (rk - rv)) * (rk / k + 1 / k ** 2))


def frac_above(rk, lh, theta, rv=RV):
    """Fraction of cylinder tissue (by area) with concentration >= theta x vessel level."""
    rstar = rv + lh * np.log2(1.0 / theta)
    rk = np.asarray(rk, dtype=float)
    return np.clip((np.minimum(rstar, rk) ** 2 - rv ** 2) / (rk ** 2 - rv ** 2), 0.0, 1.0)


FREF = float(mean_exposure(REF_RK, REF_LH))


def f_perf(rk, lh):
    return mean_exposure(rk, lh) / FREF


def multiplier(fph, fperf):
    return 1.0 / (fph * fperf)


# ------------------------------------------------------------ simulation
def simulate(n=N_DRAWS, seed=SEED):
    rng = np.random.default_rng(seed)
    pe = rng.uniform(6.4, 7.2, n)
    pi = rng.uniform(7.0, 7.4, n)
    rk = rng.uniform(50, 200, n)
    lh = rng.uniform(40, 50, n)
    fperf = f_perf(rk, lh)
    out = {"inputs": {"pHe": pe, "pHi": pi, "Krogh radius": rk, "half-distance": lh},
           "fperf": fperf, "M": {}, "fpH": {}}
    for name, (_, p, rng_pka) in DRUGS.items():
        pk = rng.uniform(*rng_pka, n) if rng_pka else p
        fp = f_ph(name, pe, pi, pk)
        out["fpH"][name] = fp
        out["M"][name] = multiplier(fp, fperf)
    return out


def r2(x):
    return round(float(x), 2)


def compute_results(n=N_DRAWS, seed=SEED):
    R = {}
    h, w0 = 170.0, 70.0
    R["bsa"] = {}
    for loss in (0, 5, 10, 15, 20, 25):
        w = w0 * (1 - loss / 100)
        R["bsa"][loss] = {
            "dubois": r2(100 * (1 - bsa_dubois(w, h) / bsa_dubois(w0, h))),
            "mosteller": r2(100 * (1 - bsa_mosteller(w, h) / bsa_mosteller(w0, h)))}

    val = {}
    for name in DRUGS:
        pred = ratio(name, 7.4, MCF7_PHI[7.4]) / ratio(name, 6.8, MCF7_PHI[6.8])
        rng_pka = DRUGS[name][2]
        rr = None
        if rng_pka:
            rr = [r2(ratio(name, 7.4, 7.2, k) / ratio(name, 6.8, 7.05, k)) for k in rng_pka]
        val[name] = {
            "pred_uptake_ratio_7.4_vs_6.8": r2(pred), "range": rr,
            "obs_uptake": r2(OBS_DOX_UPTAKE[0] / OBS_DOX_UPTAKE[1]) if name == "Doxorubicin" else None,
            "obs_LD50_ratio_6.8_over_7.4":
                r2(OBS_LD50[name][0] / OBS_LD50[name][1]) if name in OBS_LD50 else None}
    R["validation"] = val

    # Gerweck 2006: pHe lowered by 0.2 at fixed pHi 7.2 (chlorambucil vs doxorubicin)
    R["gerweck_ratio"] = []
    for pe in np.arange(6.6, 7.21, 0.1):
        up_acid = ratio("Chlorambucil", pe - 0.2, 7.2) / ratio("Chlorambucil", pe, 7.2)
        up_base = ratio("Doxorubicin", pe - 0.2, 7.2) / ratio("Doxorubicin", pe, 7.2)
        R["gerweck_ratio"].append((round(float(pe), 1), r2(up_acid / up_base)))

    R["fpH"] = {n_: {str(pe): r2(f_ph(n_, pe, 7.2)) for pe in (6.6, 6.8, 7.0, 7.2)} for n_ in DRUGS}
    R["fperf"] = {int(rk): {"mean": r2(mean_exposure(rk, REF_LH)), "frac>=0.25": r2(frac_above(rk, 45, 0.25)),
                            "frac>=0.5": r2(frac_above(rk, 45, 0.5))} for rk in (50, 75, 100, 150, 200)}
    R["fperf_ref_R50"] = round(FREF, 3)

    sim = simulate(n, seed)
    R["mc"] = {}
    for name, M in sim["M"].items():
        fp = sim["fpH"][name]
        R["mc"][name] = {
            "fpH_median": r2(np.median(fp)),
            "fpH_IQR": [r2(x) for x in np.percentile(fp, [25, 75])],
            "M_median": r2(np.median(M)),
            "M_5_95": [r2(x) for x in np.percentile(M, [5, 95])],
            **{f"P(M<={hd})": round(float(np.mean(M <= hd)), 3) for hd in (1.0, 1.25, 1.5, 2.0)}}
    M_dox = sim["M"]["Doxorubicin"]
    R["sens_dox"] = {k: r2(spearmanr(v, M_dox)[0]) for k, v in sim["inputs"].items()}
    Mp = 1.0 / sim["fperf"]
    R["M_perf_only"] = {"median": r2(np.median(Mp)), "5_95": [r2(x) for x in np.percentile(Mp, [5, 95])]}
    return R, sim


# --------------------------------------------------------------- figures
def make_figures(sim, outdir="figures"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
        "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
        "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True,
        "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
    C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.4), dpi=300)
    x = np.linspace(6.3, 7.4, 200)
    for i, n in enumerate(["Doxorubicin", "Mitoxantrone", "Chlorambucil", "5-Fluorouracil"]):
        ax[0].plot(x, f_ph(n, x, REF_PHI), color=C[i], lw=1.6, label=n)
    ax[0].axhline(1, color="#999999", lw=0.8, ls="--")
    ax[0].set_yscale("log")
    ax[0].set_yticks([0.125, 0.25, 0.5, 1, 2, 4])
    ax[0].set_yticklabels(["0.125", "0.25", "0.5", "1", "2", "4"])
    ax[0].minorticks_off()
    ax[0].set_ylim(0.08, 30)
    ax[0].set_xlabel("Tumor extracellular pH")
    ax[0].set_ylabel("$f_{pH}$ (relative to pHe 7.4)")
    ax[0].set_title("A  Ion trapping", loc="left", fontsize=9, fontweight="bold")
    ax[0].legend(frameon=False, fontsize=6.5, loc="upper right")

    names = ["Doxorubicin", "Daunorubicin", "Mitoxantrone", "Chlorambucil", "5-Fluorouracil"]
    xs = np.arange(len(names))
    pred = [ratio(n, 7.4, 7.2) / ratio(n, 6.8, 7.05) for n in names]
    obs = [OBS_LD50[n][0] / OBS_LD50[n][1] for n in names]
    ax[1].scatter(xs - 0.12, pred, s=28, color=C[0], label="Predicted uptake ratio", zorder=3)
    ax[1].scatter(xs + 0.12, obs, s=28, marker="s", color=C[1], label="Observed potency ratio", zorder=3)
    ax[1].scatter([0.12], [OBS_DOX_UPTAKE[0] / OBS_DOX_UPTAKE[1]], s=40, marker="D", color=C[2],
                  label="Observed uptake ratio", zorder=4)
    lo, hi = [ratio("Mitoxantrone", 7.4, 7.2, k) / ratio("Mitoxantrone", 6.8, 7.05, k)
              for k in DRUGS["Mitoxantrone"][2]]
    ax[1].vlines(2 - 0.12, lo, hi, color=C[0], lw=1.4)
    ax[1].axhline(1, color="#999999", lw=0.8, ls="--")
    ax[1].set_yscale("log")
    ax[1].set_yticks([0.4, 0.6, 1, 2, 3])
    ax[1].set_yticklabels(["0.4", "0.6", "1", "2", "3"])
    ax[1].minorticks_off()
    ax[1].set_ylim(0.3, 4.2)
    ax[1].set_xticks(xs)
    ax[1].set_xticklabels(["DOX", "DNR", "MTX", "CHL", "5-FU"], fontsize=7.5)
    ax[1].set_ylabel("pHe 7.4 vs 6.8 (ratio)")
    ax[1].set_title("B  MCF-7 check", loc="left", fontsize=9, fontweight="bold")
    ax[1].legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)

    rk = np.linspace(50, 200, 60)
    for j, lh in enumerate((40, 50)):
        ax[2].plot(rk, mean_exposure(rk, lh), color=C[j], lw=1.6, label=f"Half-distance {lh} µm")
    ax[2].set_ylim(0, 1)
    ax[2].set_xlabel("Tissue radius per vessel (µm)")
    ax[2].set_ylabel("Mean / perivascular exposure")
    ax[2].set_title("C  Vessel distance", loc="left", fontsize=9, fontweight="bold")
    ax[2].legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_model.png"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 2.8), dpi=300)
    order = ["Chlorambucil", "5-Fluorouracil", "Epirubicin", "Mitoxantrone", "Doxorubicin"]
    bp = ax.boxplot([np.log10(sim["M"][n]) for n in order], orientation="horizontal", whis=(5, 95),
                    showfliers=False, widths=0.5, patch_artist=True,
                    medianprops=dict(color="#191919", lw=1.4))
    for b in bp["boxes"]:
        b.set(facecolor="#b6d5f8", edgecolor="#2370cd")
    for hd, ls in [(1.0, "-"), (1.5, "--"), (2.0, ":")]:
        ax.axvline(np.log10(hd), color="#666666", lw=0.9, ls=ls)
        ax.text(np.log10(hd) + 0.01, 5.45, f"×{hd:g}", fontsize=7, color="#666666")
    ax.set_yticklabels(order)
    ticks = [0.5, 1, 2, 4, 8, 16]
    ax.set_xticks(np.log10(ticks))
    ax.set_xticklabels([f"×{t:g}" for t in ticks])
    ax.set_xlabel("Dose multiplier needed to restore reference tumor exposure (log scale)")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_mc.png"))
    plt.close(fig)


def main():
    R, sim = compute_results()
    with open("results.json", "w") as f:
        json.dump(R, f, indent=1)
    make_figures(sim)
    print(json.dumps(R, indent=1))


if __name__ == "__main__":
    main()

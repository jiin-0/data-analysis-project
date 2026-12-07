from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd

from common import PROJECT_ROOT, PROCESSED_DIR

FIG_DIR = PROJECT_ROOT / "results" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
CONDITION_DIR = PROCESSED_DIR / "condition_analysis"


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG_DIR / name, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    compound = pd.read_csv(PROCESSED_DIR / "similarity_compound_summary.csv")
    robust = compound[(compound["n_gnps"] >= 2) & (compound["n_mona"] >= 2)].copy()

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist(compound["median_cosine"], bins=40)
    ax.axvline(compound["median_cosine"].median(), linestyle="--", label=f"Median = {compound['median_cosine'].median():.3f}")
    ax.set_xlabel("Compound-level median cosine similarity")
    ax.set_ylabel("Number of compound-adduct groups")
    ax.set_title("Distribution of MS/MS reproducibility")
    ax.legend()
    save(fig, "01_compound_similarity_distribution.png")

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.boxplot(
        [compound["median_cosine"], robust["median_cosine"]],
        tick_labels=[f"All\n(n={len(compound):,})", f"Robust\n(n={len(robust):,})"],
        showfliers=False,
    )
    ax.set_ylabel("Compound-level median cosine similarity")
    ax.set_title("Sensitivity analysis using robust compounds")
    save(fig, "02_all_vs_robust.png")

    adduct = pd.read_csv(CONDITION_DIR / "adduct_summary.csv")
    adduct = adduct[adduct["n_compounds"] >= 20].copy()
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.bar(adduct["adduct"], adduct["median_cosine"])
    ax.set_xlabel("Adduct")
    ax.set_ylabel("Median cosine similarity")
    ax.set_ylim(0, 1)
    ax.set_title("MS/MS reproducibility by adduct")
    save(fig, "03_adduct_similarity.png")

    peak = pd.read_csv(CONDITION_DIR / "peak_ratio_summary.csv")
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(peak["peak_ratio_group"], peak["median_cosine"], marker="o")
    ax.set_xlabel("Ratio of peak counts between paired spectra")
    ax.set_ylabel("Median cosine similarity")
    ax.set_ylim(0, 1)
    ax.set_title("Similarity decreases as spectral richness diverges")
    save(fig, "04_peak_count_ratio.png")

    precursor = pd.read_csv(CONDITION_DIR / "precursor_diff_summary.csv")
    precursor = precursor[precursor["n_pairs"] >= 100].copy()
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.bar(precursor["precursor_diff_group"], precursor["median_cosine"])
    ax.set_xlabel("Absolute precursor m/z difference (Da)")
    ax.set_ylabel("Median cosine similarity")
    ax.set_ylim(0, 1)
    ax.set_title("MS/MS similarity by precursor m/z agreement")
    ax.tick_params(axis="x", rotation=20)
    save(fig, "05_precursor_difference.png")

    fragment = pd.read_csv(PROCESSED_DIR / "fragment_size_compound_summary.csv")
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(fragment["fragment_ratio_bin"], fragment["median_cosine"], marker="o")
    ax.set_xlabel("Fragment m/z / precursor m/z")
    ax.set_ylabel("Compound-level median cosine similarity")
    ax.set_ylim(0, 1)
    ax.set_title("MS/MS reproducibility by relative fragment size")
    save(fig, "06_fragment_size_similarity.png")

    print("visualization complete:", FIG_DIR)


if __name__ == "__main__":
    main()

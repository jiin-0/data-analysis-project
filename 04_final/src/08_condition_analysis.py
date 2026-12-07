from __future__ import annotations

import numpy as np
import pandas as pd

from common import PROCESSED_DIR

INPUT_FILE = PROCESSED_DIR / "similarity_with_metadata.csv"
OUTPUT_DIR = PROCESSED_DIR / "condition_analysis"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def main():
    df = pd.read_csv(INPUT_FILE)
    df = df[df["cosine_similarity"].notna()].copy()

    adduct = df.groupby("adduct", dropna=False).agg(
        n_pairs=("cosine_similarity", "size"),
        n_compounds=("inchikey", "nunique"),
        mean_cosine=("cosine_similarity", "mean"),
        median_cosine=("cosine_similarity", "median"),
        q25=("cosine_similarity", lambda x: x.quantile(.25)),
        q75=("cosine_similarity", lambda x: x.quantile(.75)),
    ).reset_index().sort_values("n_pairs", ascending=False)
    adduct.to_csv(OUTPUT_DIR / "adduct_summary.csv", index=False)

    df["precursor_mz_diff"] = (df["gnps_precursor_mz"] - df["mona_precursor_mz"]).abs()
    df["precursor_diff_group"] = pd.cut(
        df["precursor_mz_diff"],
        bins=[0, .001, .005, .01, .02, np.inf],
        labels=["<0.001", "0.001-0.005", "0.005-0.01", "0.01-0.02", ">=0.02"],
        include_lowest=True,
        right=False,
    )
    precursor = df.groupby("precursor_diff_group", observed=True).agg(
        n_pairs=("cosine_similarity", "size"),
        n_compounds=("inchikey", "nunique"),
        mean_cosine=("cosine_similarity", "mean"),
        median_cosine=("cosine_similarity", "median"),
    ).reset_index()
    precursor.to_csv(OUTPUT_DIR / "precursor_diff_summary.csv", index=False)

    min_peaks = np.minimum(df["gnps_n_peaks"], df["mona_n_peaks"])
    max_peaks = np.maximum(df["gnps_n_peaks"], df["mona_n_peaks"])
    df["peak_count_ratio"] = max_peaks / min_peaks
    df["peak_ratio_group"] = pd.cut(
        df["peak_count_ratio"],
        bins=[1, 1.5, 2, 3, 5, np.inf],
        labels=["1-1.5x", "1.5-2x", "2-3x", "3-5x", ">=5x"],
        include_lowest=True,
        right=False,
    )
    peak = df.groupby("peak_ratio_group", observed=True).agg(
        n_pairs=("cosine_similarity", "size"),
        n_compounds=("inchikey", "nunique"),
        mean_cosine=("cosine_similarity", "mean"),
        median_cosine=("cosine_similarity", "median"),
    ).reset_index()
    peak.to_csv(OUTPUT_DIR / "peak_ratio_summary.csv", index=False)

    df["similarity_group"] = pd.cut(
        df["cosine_similarity"],
        bins=[-.001, .4, .7, .9, 1.001],
        labels=["<0.4", "0.4-0.7", "0.7-0.9", ">=0.9"],
    )
    similarity_group = df["similarity_group"].value_counts(sort=False).rename_axis("similarity_group").reset_index(name="n_pairs")
    similarity_group["percent"] = similarity_group["n_pairs"] / len(df) * 100
    similarity_group.to_csv(OUTPUT_DIR / "similarity_group_summary.csv", index=False)

    print("\n========== ADDUCT ==========")
    print(adduct)
    print("\n========== PRECURSOR M/Z DIFF ==========")
    print(precursor)
    print("\n========== PEAK COUNT RATIO ==========")
    print(peak)
    print("\n========== SIMILARITY GROUP ==========")
    print(similarity_group)


if __name__ == "__main__":
    main()

from __future__ import annotations

import pandas as pd

from common import PROCESSED_DIR

PAIR_FILE = PROCESSED_DIR / "gnps_mona_pairs_final.csv"
SIM_FILE = PROCESSED_DIR / "similarity_full.csv"
OUTPUT_FILE = PROCESSED_DIR / "similarity_with_metadata.csv"
COMPOUND_FILE = PROCESSED_DIR / "similarity_compound_summary.csv"


def main():
    pairs = pd.read_csv(PAIR_FILE)
    sim = pd.read_csv(SIM_FILE)
    sim_cols = ["pair_id", "cosine_similarity", "matched_peaks", "gnps_n_peaks", "mona_n_peaks"]
    merged = pairs.merge(sim[sim_cols], on="pair_id", how="left", validate="one_to_one")
    merged.to_csv(OUTPUT_FILE, index=False)

    valid = merged[merged["cosine_similarity"].notna()].copy()
    compound = valid.groupby(["inchikey", "adduct"], as_index=False).agg(
        n_pairs=("cosine_similarity", "size"),
        n_gnps=("gnps_spectrum_id", "nunique"),
        n_mona=("mona_spectrum_id", "nunique"),
        mean_cosine=("cosine_similarity", "mean"),
        median_cosine=("cosine_similarity", "median"),
        std_cosine=("cosine_similarity", "std"),
        median_matched_peaks=("matched_peaks", "median"),
    )
    compound.to_csv(COMPOUND_FILE, index=False)

    robust = compound[(compound["n_gnps"] >= 2) & (compound["n_mona"] >= 2)]
    print("\n========== COMPOUND-LEVEL SUMMARY ==========")
    print(f"compound-adduct groups: {len(compound):,}")
    print(f"robust groups (>=2 spectra in both DBs): {len(robust):,}")
    print("all median cosine:", compound["median_cosine"].median())
    print("robust median cosine:", robust["median_cosine"].median())
    print("pair count distribution:")
    print(compound["n_pairs"].describe(percentiles=[.5,.75,.9,.95,.99]))


if __name__ == "__main__":
    main()

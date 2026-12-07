from __future__ import annotations

import numpy as np
import pandas as pd

from common import PROCESSED_DIR, PPM_TOLERANCE

GNPS_FILE = PROCESSED_DIR / "gnps_usable_metadata.csv"
MONA_FILE = PROCESSED_DIR / "mona_usable_metadata.csv"
OUTPUT_ALL = PROCESSED_DIR / "gnps_mona_pairs_all.csv"
OUTPUT_FINAL = PROCESSED_DIR / "gnps_mona_pairs_final.csv"


def main():
    gnps = pd.read_csv(GNPS_FILE)
    mona = pd.read_csv(MONA_FILE)

    gnps_pair = gnps[[
        "spectrum_id", "compound_name", "inchikey", "adduct_final", "precursor_mz",
        "instrument", "library", "submitter", "adduct_status", "adduct_ppm_error"
    ]].rename(columns={
        "spectrum_id": "gnps_spectrum_id",
        "compound_name": "gnps_compound_name",
        "adduct_final": "adduct",
        "precursor_mz": "gnps_precursor_mz",
        "instrument": "gnps_instrument",
        "library": "gnps_library",
        "submitter": "gnps_submitter",
        "adduct_status": "gnps_adduct_status",
        "adduct_ppm_error": "gnps_adduct_ppm_error",
    })

    mona_pair = mona[[
        "spectrum_id", "compound_name", "inchikey", "adduct_final", "precursor_mz",
        "instrument", "instrument_type", "library", "institution", "collision_energy",
        "adduct_status", "adduct_ppm_error"
    ]].rename(columns={
        "spectrum_id": "mona_spectrum_id",
        "compound_name": "mona_compound_name",
        "adduct_final": "adduct",
        "precursor_mz": "mona_precursor_mz",
        "instrument": "mona_instrument",
        "instrument_type": "mona_instrument_type",
        "library": "mona_library",
        "institution": "mona_institution",
        "collision_energy": "mona_collision_energy",
        "adduct_status": "mona_adduct_status",
        "adduct_ppm_error": "mona_adduct_ppm_error",
    })

    pairs = gnps_pair.merge(
        mona_pair,
        on=["inchikey", "adduct"],
        how="inner",
        validate="many_to_many",
    )
    pairs["gnps_precursor_mz"] = pd.to_numeric(pairs["gnps_precursor_mz"], errors="coerce")
    pairs["mona_precursor_mz"] = pd.to_numeric(pairs["mona_precursor_mz"], errors="coerce")
    pairs["precursor_mz_diff"] = (pairs["gnps_precursor_mz"] - pairs["mona_precursor_mz"]).abs()
    mean_precursor = pairs[["gnps_precursor_mz", "mona_precursor_mz"]].mean(axis=1)
    pairs["precursor_mz_ppm"] = pairs["precursor_mz_diff"] / mean_precursor * 1_000_000
    pairs = pairs.reset_index(drop=True)
    pairs.insert(0, "pair_id", np.arange(len(pairs), dtype=np.int64))
    pairs.to_csv(OUTPUT_ALL, index=False)

    final = pairs[pairs["precursor_mz_ppm"].le(PPM_TOLERANCE)].copy()
    final.to_csv(OUTPUT_FINAL, index=False)

    print("\n========== PAIR GENERATION ==========")
    print(f"all pairs: {len(pairs):,}")
    print(f"within {PPM_TOLERANCE} ppm: {len(final):,} ({len(final)/len(pairs)*100:.2f}%)")
    print(f"unique InChIKey + adduct: {final[['inchikey','adduct']].drop_duplicates().shape[0]:,}")
    print("99th percentile |delta m/z|:", final["precursor_mz_diff"].quantile(0.99))
    print(">1 Da pairs:", int((final["precursor_mz_diff"] > 1).sum()))
    print("final:", OUTPUT_FINAL)


if __name__ == "__main__":
    main()

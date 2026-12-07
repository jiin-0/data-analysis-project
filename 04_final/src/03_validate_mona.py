from __future__ import annotations

import pandas as pd
from tqdm import tqdm

from common import PROCESSED_DIR, normalize_adduct, structure_info, validate_adduct

INPUT_FILE = PROCESSED_DIR / "mona_candidate_metadata.csv"
OUTPUT_VALIDATED = PROCESSED_DIR / "mona_validated_metadata.csv"
OUTPUT_USABLE = PROCESSED_DIR / "mona_usable_metadata.csv"


def main():
    mona = pd.read_csv(INPUT_FILE)
    mona["precursor_mz"] = pd.to_numeric(mona["precursor_mz"], errors="coerce")
    mona["adduct_normalized"] = mona["adduct_raw"].apply(normalize_adduct)

    cache = {}
    masses = []
    for row in tqdm(mona.itertuples(index=False), total=len(mona), desc="MoNA exact mass"):
        key = (getattr(row, "inchi", None), getattr(row, "smiles", None))
        if key not in cache:
            _, cache[key] = structure_info(*key)
        masses.append(cache[key])
    mona["neutral_exact_mass"] = masses

    validation = []
    for row in tqdm(mona.itertuples(index=False), total=len(mona), desc="MoNA adduct validation"):
        validation.append(validate_adduct(
            row.neutral_exact_mass,
            row.precursor_mz,
            row.adduct_normalized,
        ))
    mona = pd.concat([mona.reset_index(drop=True), pd.DataFrame(validation)], axis=1)
    mona["adduct_final"] = mona["validated_adduct"].where(
        mona["adduct_status"].isin(["match", "corrected"])
    )

    mona.to_csv(OUTPUT_VALIDATED, index=False)
    usable = mona[mona["adduct_final"].notna()].copy()
    usable.to_csv(OUTPUT_USABLE, index=False)

    print("\n========== MoNA ADDUCT VALIDATION ==========")
    print(mona["adduct_status"].value_counts(dropna=False))
    print(f"usable: {len(usable):,} / {len(mona):,}")
    print("validated:", OUTPUT_VALIDATED)
    print("usable:", OUTPUT_USABLE)


if __name__ == "__main__":
    main()

from __future__ import annotations

import requests
import ijson
import pandas as pd
from tqdm import tqdm

from common import (
    PROCESSED_DIR,
    PPM_TOLERANCE,
    clean_text,
    normalize_adduct,
    structure_info,
    validate_adduct,
    valid_inchikey,
)

GNPS_URL = "https://external.gnps2.org/gnpslibraryjson"
OUTPUT_VALIDATED = PROCESSED_DIR / "gnps_validated_metadata.csv"
OUTPUT_USABLE = PROCESSED_DIR / "gnps_usable_metadata.csv"


def main():
    rows = []
    structure_cache = {}
    counters = {
        "total": 0,
        "positive": 0,
        "valid_inchikey": 0,
        "match": 0,
        "corrected": 0,
        "no_match": 0,
        "cannot_validate": 0,
    }

    response = requests.get(GNPS_URL, stream=True, timeout=(30, 300))
    response.raise_for_status()
    response.raw.decode_content = True

    for record in tqdm(ijson.items(response.raw, "item"), desc="GNPS metadata"):
        counters["total"] += 1
        ion_mode = clean_text(record.get("Ion_Mode"))
        if ion_mode is None or ion_mode.lower() != "positive":
            continue
        counters["positive"] += 1

        ms_level = clean_text(record.get("ms_level"))
        if ms_level is not None and ms_level.upper() not in {"2", "MS2"}:
            continue

        inchi = clean_text(record.get("INCHI"))
        smiles = clean_text(record.get("Smiles"))
        cache_key = (inchi, smiles)
        if cache_key not in structure_cache:
            structure_cache[cache_key] = structure_info(inchi, smiles)
        inchikey, neutral_mass = structure_cache[cache_key]
        if not valid_inchikey(inchikey):
            continue
        counters["valid_inchikey"] += 1

        precursor_mz = pd.to_numeric(record.get("Precursor_MZ"), errors="coerce")
        raw_adduct = clean_text(record.get("Adduct"))
        normalized_adduct = normalize_adduct(raw_adduct)
        validation = validate_adduct(
            neutral_mass,
            precursor_mz,
            normalized_adduct,
            ppm_tolerance=PPM_TOLERANCE,
        )
        status = validation["adduct_status"]
        counters[status] += 1
        adduct_final = validation["validated_adduct"] if status in {"match", "corrected"} else None

        rows.append({
            "database": "GNPS",
            "spectrum_id": clean_text(record.get("SpectrumID") or record.get("spectrum_id")),
            "compound_name": clean_text(record.get("Compound_Name")),
            "inchikey": inchikey,
            "inchi": inchi,
            "smiles": smiles,
            "adduct_raw": raw_adduct,
            "adduct_normalized": normalized_adduct,
            "validated_adduct": validation["validated_adduct"],
            "adduct_final": adduct_final,
            "adduct_status": status,
            "adduct_ppm_error": validation["adduct_ppm_error"],
            "precursor_mz": precursor_mz,
            "neutral_exact_mass": neutral_mass,
            "validated_mz": validation["validated_mz"],
            "ion_mode": "positive",
            "instrument": clean_text(record.get("Instrument")),
            "library": clean_text(record.get("library_membership")),
            "submitter": clean_text(record.get("Data_Collector") or record.get("submit_user")),
        })

    response.close()
    gnps = pd.DataFrame(rows)
    usable = gnps[gnps["adduct_final"].notna()].copy()
    gnps.to_csv(OUTPUT_VALIDATED, index=False)
    usable.to_csv(OUTPUT_USABLE, index=False)

    print("\n========== GNPS PREPARATION ==========")
    for k, v in counters.items():
        print(f"{k}: {v:,}")
    print(f"usable spectra: {len(usable):,}")
    print(f"unique InChIKey + adduct: {usable[['inchikey','adduct_final']].drop_duplicates().shape[0]:,}")
    print("validated:", OUTPUT_VALIDATED)
    print("usable:", OUTPUT_USABLE)


if __name__ == "__main__":
    main()

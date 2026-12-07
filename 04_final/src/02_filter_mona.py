from __future__ import annotations

import json
import ijson
import pandas as pd
from tqdm import tqdm

from common import RAW_DIR, PROCESSED_DIR, clean_text, metadata_to_dict

MONA_FILE = RAW_DIR / "MoNA_LC-MS-MS_Positive_Mode.json"
GNPS_FILE = PROCESSED_DIR / "gnps_usable_metadata.csv"
OUTPUT_META = PROCESSED_DIR / "mona_candidate_metadata.csv"
OUTPUT_SPECTRA = PROCESSED_DIR / "mona_candidate_spectra.jsonl"


def get_compound_name(compound):
    names = compound.get("names") or []
    for item in names:
        if not isinstance(item, dict):
            continue
        if not item.get("computed", False):
            name = clean_text(item.get("name"))
            if name:
                return name
    if names and isinstance(names[0], dict):
        return clean_text(names[0].get("name"))
    return None


def extract_structure(compound):
    inchi = clean_text(compound.get("inchi"))
    inchikey = clean_text(compound.get("inchiKey"))
    cmeta = metadata_to_dict(compound.get("metaData"))
    smiles = clean_text(cmeta.get("smiles") or compound.get("smiles"))
    return inchi, inchikey, smiles


def is_gnps_origin(record):
    library = record.get("library") or {}
    library_name = clean_text(library.get("library") if isinstance(library, dict) else library)
    tags = record.get("tags") or []
    tag_text = " ".join(
        str(tag.get("text", "")) for tag in tags if isinstance(tag, dict)
    ).lower()
    sid = clean_text(record.get("id")) or ""
    return (
        (library_name is not None and "gnps" in library_name.lower())
        or "gnps" in tag_text
        or sid.upper().startswith("CCMSLIB")
    )


def main():
    gnps = pd.read_csv(GNPS_FILE, usecols=["inchikey"])
    target_inchikeys = set(gnps["inchikey"].dropna().astype(str).str.strip())
    print(f"GNPS target InChIKeys: {len(target_inchikeys):,}")

    rows = []
    counts = {"total": 0, "candidate": 0, "gnps_origin_removed": 0}

    with open(MONA_FILE, "rb") as f, open(OUTPUT_SPECTRA, "w", encoding="utf-8") as out:
        for record in tqdm(ijson.items(f, "item"), desc="MoNA candidate scan"):
            counts["total"] += 1
            compounds = record.get("compound") or []
            if not compounds:
                continue
            compound = compounds[0]
            inchi, inchikey, smiles = extract_structure(compound)
            if inchikey not in target_inchikeys:
                continue

            meta = metadata_to_dict(record.get("metaData"))
            ion_mode = clean_text(meta.get("ionization mode"))
            if ion_mode is not None and ion_mode.lower() != "positive":
                continue
            ms_level = clean_text(meta.get("ms level"))
            if ms_level is not None and ms_level.upper() not in {"MS2", "2"}:
                continue

            if is_gnps_origin(record):
                counts["gnps_origin_removed"] += 1
                continue

            library = record.get("library") or {}
            library_name = clean_text(library.get("library") if isinstance(library, dict) else library)
            submitter = record.get("submitter") or {}
            institution = clean_text(submitter.get("institution") if isinstance(submitter, dict) else None)
            spectrum_id = clean_text(record.get("id"))
            if spectrum_id is None:
                continue

            rows.append({
                "database": "MoNA",
                "spectrum_id": spectrum_id,
                "compound_name": get_compound_name(compound),
                "inchikey": inchikey,
                "inchi": inchi,
                "smiles": smiles,
                "adduct_raw": clean_text(meta.get("precursor type")),
                "ion_mode": ion_mode,
                "ms_level": ms_level,
                "precursor_mz": clean_text(meta.get("precursor m/z")),
                "collision_energy": clean_text(meta.get("collision energy")),
                "instrument": clean_text(meta.get("instrument")),
                "instrument_type": clean_text(meta.get("instrument type")),
                "library": library_name,
                "institution": institution,
            })
            out.write(json.dumps({
                "database": "MoNA",
                "spectrum_id": spectrum_id,
                "inchikey": inchikey,
                "spectrum": record.get("spectrum"),
            }, ensure_ascii=False) + "\n")
            counts["candidate"] += 1

    pd.DataFrame(rows).to_csv(OUTPUT_META, index=False)
    print("\n========== MoNA CANDIDATE FILTER ==========")
    for k, v in counts.items():
        print(f"{k}: {v:,}")
    print("metadata:", OUTPUT_META)
    print("spectra:", OUTPUT_SPECTRA)


if __name__ == "__main__":
    main()

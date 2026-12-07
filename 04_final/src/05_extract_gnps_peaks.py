from __future__ import annotations

import json
import requests
import pandas as pd
from tqdm import tqdm

from common import PROCESSED_DIR

PAIR_FILE = PROCESSED_DIR / "gnps_mona_pairs_final.csv"
OUTPUT_FILE = PROCESSED_DIR / "gnps_matched_spectra.jsonl"
MISSING_FILE = PROCESSED_DIR / "gnps_peak_missing.csv"
GNPS_MGF_URL = "https://external.gnps2.org/gnpslibrary/ALL_GNPS.mgf"
FLUSH_EVERY = 100


def parse_mgf_block(lines):
    metadata, peaks = {}, []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if "=" in line:
            key, value = line.split("=", 1)
            metadata[key.strip().upper()] = value.strip()
            continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                peaks.append([float(parts[0]), float(parts[1])])
            except ValueError:
                pass
    return metadata, peaks


def load_completed_ids(path):
    completed = set()
    if not path.exists():
        return completed
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            sid = rec.get("spectrum_id")
            peaks = rec.get("peaks")
            if sid and isinstance(peaks, list) and len(peaks) > 0:
                completed.add(str(sid))
    return completed


def main():
    pairs = pd.read_csv(PAIR_FILE, usecols=["gnps_spectrum_id"])
    target_ids = set(pairs["gnps_spectrum_id"].dropna().astype(str).str.strip())
    completed = load_completed_ids(OUTPUT_FILE)
    remaining = target_ids - completed
    print(f"target: {len(target_ids):,}")
    print(f"already valid: {len(completed):,}")
    print(f"remaining: {len(remaining):,}")
    if not remaining:
        print("All GNPS spectra already available.")
        return

    found = set()
    block = []
    inside = False
    pending = 0

    with requests.get(GNPS_MGF_URL, stream=True, timeout=(30, 300)) as response:
        response.raise_for_status()
        with open(OUTPUT_FILE, "a", encoding="utf-8") as out, tqdm(desc="GNPS MGF lines", unit=" lines", dynamic_ncols=True) as bar:
            for raw in response.iter_lines():
                bar.update(1)
                if not raw:
                    continue
                line = raw.decode("utf-8", errors="replace").strip()
                if line.upper() == "BEGIN IONS":
                    block, inside = [], True
                    continue
                if not inside:
                    continue
                if line.upper() == "END IONS":
                    metadata, peaks = parse_mgf_block(block)
                    sid = metadata.get("SPECTRUMID")
                    if sid is not None:
                        sid = sid.strip()
                        if sid in remaining and sid not in found and peaks:
                            out.write(json.dumps({
                                "database": "GNPS",
                                "spectrum_id": sid,
                                "precursor_mz": metadata.get("PEPMASS"),
                                "peaks": peaks,
                            }, ensure_ascii=False) + "\n")
                            found.add(sid)
                            pending += 1
                            bar.set_postfix(extracted=f"{len(found):,}", remaining=f"{len(remaining)-len(found):,}")
                            if pending >= FLUSH_EVERY:
                                out.flush()
                                pending = 0
                    block, inside = [], False
                    if len(found) == len(remaining):
                        break
                    continue
                block.append(line)
            out.flush()

    all_found = completed | found
    missing = sorted(target_ids - all_found)
    pd.DataFrame({"spectrum_id": missing}).to_csv(MISSING_FILE, index=False)
    print(f"acquired: {len(all_found):,} / {len(target_ids):,}")
    print(f"missing: {len(missing):,}")


if __name__ == "__main__":
    main()

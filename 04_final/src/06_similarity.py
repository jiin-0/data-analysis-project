from __future__ import annotations

import numpy as np
import pandas as pd
from tqdm import tqdm

from common import (
    PROCESSED_DIR,
    MZ_TOLERANCE,
    NOISE_THRESHOLD,
    PRECURSOR_WINDOW,
    MIN_PEAKS,
    MAX_PEAKS,
    load_jsonl_spectra,
    preprocess_spectrum,
    cosine_similarity,
)

PAIR_FILE = PROCESSED_DIR / "gnps_mona_pairs_final.csv"
GNPS_SPECTRA_FILE = PROCESSED_DIR / "gnps_matched_spectra.jsonl"
MONA_SPECTRA_FILE = (
    PROCESSED_DIR / "mona_candidate_spectra.jsonl"
    if (PROCESSED_DIR / "mona_candidate_spectra.jsonl").exists()
    else PROCESSED_DIR / "mona_matched_spectra.jsonl"
)
OUTPUT_FILE = PROCESSED_DIR / "similarity_full.csv"
SAVE_EVERY = 50_000


def main():
    pairs = pd.read_csv(PAIR_FILE)
    completed_ids = set()
    if OUTPUT_FILE.exists():
        existing = pd.read_csv(OUTPUT_FILE, usecols=["pair_id"])
        completed_ids = set(existing["pair_id"].astype(np.int64))
    remaining = pairs[~pairs["pair_id"].astype(np.int64).isin(completed_ids)].copy()
    print(f"all pairs: {len(pairs):,}")
    print(f"remaining: {len(remaining):,}")
    if remaining.empty:
        return

    gnps_ids = set(remaining["gnps_spectrum_id"].astype(str))
    mona_ids = set(remaining["mona_spectrum_id"].astype(str))
    gnps_raw = load_jsonl_spectra(GNPS_SPECTRA_FILE, gnps_ids)
    mona_raw = load_jsonl_spectra(MONA_SPECTRA_FILE, mona_ids)
    print(f"GNPS loaded: {len(gnps_raw):,} / {len(gnps_ids):,}")
    print(f"MoNA loaded: {len(mona_raw):,} / {len(mona_ids):,}")

    g_cache, m_cache = {}, {}
    def processed(cache, raw, sid, precursor):
        key = (sid, precursor)
        if key not in cache:
            peaks = raw.get(sid)
            cache[key] = preprocess_spectrum(peaks, precursor) if peaks is not None else np.empty((0, 2))
        return cache[key]

    buffer = []
    write_header = not OUTPUT_FILE.exists()
    for row in tqdm(remaining.itertuples(index=False), total=len(remaining), desc="Cosine similarity"):
        gid = str(row.gnps_spectrum_id)
        mid = str(row.mona_spectrum_id)
        gp = pd.to_numeric(row.gnps_precursor_mz, errors="coerce")
        mp = pd.to_numeric(row.mona_precursor_mz, errors="coerce")
        g = processed(g_cache, gnps_raw, gid, gp)
        m = processed(m_cache, mona_raw, mid, mp)
        score, matched = cosine_similarity(g, m, tolerance=MZ_TOLERANCE, min_peaks=MIN_PEAKS)
        buffer.append({
            "pair_id": int(row.pair_id),
            "gnps_spectrum_id": gid,
            "mona_spectrum_id": mid,
            "gnps_n_peaks": len(g),
            "mona_n_peaks": len(m),
            "matched_peaks": matched,
            "cosine_similarity": score,
        })
        if len(buffer) >= SAVE_EVERY:
            pd.DataFrame(buffer).to_csv(OUTPUT_FILE, mode="a", header=write_header, index=False)
            write_header = False
            buffer = []
    if buffer:
        pd.DataFrame(buffer).to_csv(OUTPUT_FILE, mode="a", header=write_header, index=False)

    result = pd.read_csv(OUTPUT_FILE)
    print("\n========== SIMILARITY ==========")
    print(f"success: {result['cosine_similarity'].notna().mean()*100:.2f}%")
    print(result["cosine_similarity"].describe(percentiles=[.1,.25,.5,.75,.9,.95,.99]))
    print("settings:", {
        "precursor_window": PRECURSOR_WINDOW,
        "noise_threshold": NOISE_THRESHOLD,
        "max_peaks": MAX_PEAKS,
        "min_peaks": MIN_PEAKS,
        "mz_tolerance": MZ_TOLERANCE,
    })


if __name__ == "__main__":
    main()

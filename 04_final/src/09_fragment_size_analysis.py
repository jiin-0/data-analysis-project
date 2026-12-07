from __future__ import annotations

import numpy as np
import pandas as pd
from tqdm import tqdm

from common import (
    PROCESSED_DIR,
    MZ_TOLERANCE,
    load_jsonl_spectra,
    preprocess_spectrum,
)

INPUT_FILE = PROCESSED_DIR / "similarity_with_metadata.csv"
GNPS_SPECTRA_FILE = PROCESSED_DIR / "gnps_matched_spectra.jsonl"
MONA_SPECTRA_FILE = (
    PROCESSED_DIR / "mona_candidate_spectra.jsonl"
    if (PROCESSED_DIR / "mona_candidate_spectra.jsonl").exists()
    else PROCESSED_DIR / "mona_matched_spectra.jsonl"
)
OUTPUT_PAIR = PROCESSED_DIR / "fragment_size_similarity.csv"
OUTPUT_PAIR_SUMMARY = PROCESSED_DIR / "fragment_size_summary.csv"
OUTPUT_COMPOUND_SUMMARY = PROCESSED_DIR / "fragment_size_compound_summary.csv"

BINS = [0.00, 0.25, 0.50, 0.75, 1.01]
LABELS = ["0-0.25", "0.25-0.50", "0.50-0.75", "0.75-1.00"]
MIN_BIN_PEAKS = 2


def cosine_for_bin(a, b, precursor, low, high):
    low_mz, high_mz = precursor * low, precursor * high
    a = a[(a[:, 0] >= low_mz) & (a[:, 0] < high_mz)]
    b = b[(b[:, 0] >= low_mz) & (b[:, 0] < high_mz)]
    if len(a) < MIN_BIN_PEAKS or len(b) < MIN_BIN_PEAKS:
        return np.nan, 0, len(a), len(b)
    ia = a[:, 1] / np.linalg.norm(a[:, 1])
    ib = b[:, 1] / np.linalg.norm(b[:, 1])
    mz_a, mz_b = a[:, 0], b[:, 0]
    used = np.zeros(len(b), dtype=bool)
    score = 0.0
    matched = 0
    for i in range(len(a)):
        left = np.searchsorted(mz_b, mz_a[i] - MZ_TOLERANCE, side="left")
        right = np.searchsorted(mz_b, mz_a[i] + MZ_TOLERANCE, side="right")
        candidates = np.arange(left, right)
        candidates = candidates[~used[candidates]]
        if len(candidates) == 0:
            continue
        best = candidates[np.argmin(np.abs(mz_b[candidates] - mz_a[i]))]
        score += ia[i] * ib[best]
        used[best] = True
        matched += 1
    return float(score), matched, len(a), len(b)


def main():
    df = pd.read_csv(INPUT_FILE)
    df = df[df["cosine_similarity"].notna()].copy()
    gnps_raw = load_jsonl_spectra(GNPS_SPECTRA_FILE, set(df["gnps_spectrum_id"].astype(str)))
    mona_raw = load_jsonl_spectra(MONA_SPECTRA_FILE, set(df["mona_spectrum_id"].astype(str)))
    g_cache, m_cache = {}, {}

    def processed(cache, raw, sid, precursor):
        key = (sid, precursor)
        if key not in cache:
            peaks = raw.get(sid)
            cache[key] = preprocess_spectrum(peaks, precursor) if peaks is not None else np.empty((0, 2))
        return cache[key]

    rows = []
    for row in tqdm(df.itertuples(index=False), total=len(df), desc="Fragment-size analysis"):
        gid, mid = str(row.gnps_spectrum_id), str(row.mona_spectrum_id)
        gp = pd.to_numeric(row.gnps_precursor_mz, errors="coerce")
        mp = pd.to_numeric(row.mona_precursor_mz, errors="coerce")
        if not np.isfinite(gp) or not np.isfinite(mp):
            continue
        precursor = (gp + mp) / 2
        g = processed(g_cache, gnps_raw, gid, gp)
        m = processed(m_cache, mona_raw, mid, mp)
        for i, label in enumerate(LABELS):
            score, matched, ng, nm = cosine_for_bin(g, m, precursor, BINS[i], BINS[i+1])
            rows.append({
                "pair_id": int(row.pair_id),
                "inchikey": row.inchikey,
                "adduct": row.adduct,
                "fragment_ratio_bin": label,
                "cosine": score,
                "matched_peaks": matched,
                "gnps_peaks": ng,
                "mona_peaks": nm,
            })

    frag = pd.DataFrame(rows)
    frag.to_csv(OUTPUT_PAIR, index=False)
    valid = frag[frag["cosine"].notna()].copy()
    pair_summary = valid.groupby("fragment_ratio_bin", as_index=False).agg(
        n_pairs=("cosine", "size"),
        n_compounds=("inchikey", "nunique"),
        mean_cosine=("cosine", "mean"),
        median_cosine=("cosine", "median"),
        q25=("cosine", lambda x: x.quantile(.25)),
        q75=("cosine", lambda x: x.quantile(.75)),
        median_matched_peaks=("matched_peaks", "median"),
    )
    pair_summary["fragment_ratio_bin"] = pd.Categorical(pair_summary["fragment_ratio_bin"], categories=LABELS, ordered=True)
    pair_summary = pair_summary.sort_values("fragment_ratio_bin")
    pair_summary.to_csv(OUTPUT_PAIR_SUMMARY, index=False)

    compound = valid.groupby(["inchikey", "adduct", "fragment_ratio_bin"], as_index=False).agg(
        median_cosine=("cosine", "median"),
        n_pairs=("cosine", "size"),
    )
    compound_summary = compound.groupby("fragment_ratio_bin", as_index=False).agg(
        n_compounds=("inchikey", "nunique"),
        mean_cosine=("median_cosine", "mean"),
        median_cosine=("median_cosine", "median"),
        q25=("median_cosine", lambda x: x.quantile(.25)),
        q75=("median_cosine", lambda x: x.quantile(.75)),
    )
    compound_summary["fragment_ratio_bin"] = pd.Categorical(compound_summary["fragment_ratio_bin"], categories=LABELS, ordered=True)
    compound_summary = compound_summary.sort_values("fragment_ratio_bin")
    compound_summary.to_csv(OUTPUT_COMPOUND_SUMMARY, index=False)

    print("\n========== FRAGMENT SIZE: COMPOUND LEVEL ==========")
    print(compound_summary)


if __name__ == "__main__":
    main()

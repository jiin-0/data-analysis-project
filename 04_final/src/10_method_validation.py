from __future__ import annotations

import pandas as pd

from common import PROCESSED_DIR

PAIR_FILE = PROCESSED_DIR / "similarity_with_metadata.csv"
COMPOUND_FILE = PROCESSED_DIR / "similarity_compound_summary.csv"
OUTPUT_FILE = PROCESSED_DIR / "method_validation_summary.csv"


def main():
    pairs = pd.read_csv(PAIR_FILE)
    compound = pd.read_csv(COMPOUND_FILE)
    valid = pairs[pairs["cosine_similarity"].notna()].copy()
    robust = compound[(compound["n_gnps"] >= 2) & (compound["n_mona"] >= 2)].copy()

    pair_median = valid["cosine_similarity"].median()
    compound_median = compound["median_cosine"].median()
    robust_median = robust["median_cosine"].median()

    metrics = {
        "similarity_success_pct": len(valid) / len(pairs) * 100,
        "precursor_within_20ppm_pct": pairs["precursor_mz_ppm"].le(20).mean() * 100,
        "precursor_diff_le_0.001Da_pct": pairs["precursor_mz_diff"].le(.001).mean() * 100,
        "precursor_diff_le_0.005Da_pct": pairs["precursor_mz_diff"].le(.005).mean() * 100,
        "pair_level_mean_cosine": valid["cosine_similarity"].mean(),
        "pair_level_median_cosine": pair_median,
        "compound_level_mean_cosine": compound["median_cosine"].mean(),
        "compound_level_median_cosine": compound_median,
        "robust_compound_count": len(robust),
        "robust_compound_mean_cosine": robust["median_cosine"].mean(),
        "robust_compound_median_cosine": robust_median,
        "robust_vs_all_median_change": robust_median - compound_median,
        "robust_vs_all_median_change_pct": (robust_median - compound_median) / compound_median * 100,
        "compound_pair_count_median": compound["n_pairs"].median(),
        "compound_pair_count_99pct": compound["n_pairs"].quantile(.99),
        "compound_pair_count_max": compound["n_pairs"].max(),
    }
    out = pd.DataFrame({"metric": metrics.keys(), "value": metrics.values()})
    out.to_csv(OUTPUT_FILE, index=False)
    print("\n========== METHOD VALIDATION ==========")
    print(out.to_string(index=False))
    print("\nNote: if the historical analysis used MoNA prefiltering by reported adduct, the final source code now fixes this by prefiltering on InChIKey only before MoNA adduct validation.")


if __name__ == "__main__":
    main()

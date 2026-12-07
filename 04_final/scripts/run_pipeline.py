from __future__ import annotations

import argparse
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = PROJECT_ROOT / "src"
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results"
LOG_ROOT = PROJECT_ROOT / "logs"

# MoNA positive-mode JSON is assumed to have already been downloaded.
MONA_RAW = RAW_DIR / "MoNA_LC-MS-MS_Positive_Mode.json"

STEPS = [
    {
        "num": 1,
        "name": "Prepare GNPS metadata + validate GNPS adducts",
        "script": "01_prepare_gnps.py",
        "requires": [],
        "outputs": [
            PROCESSED_DIR / "gnps_validated_metadata.csv",
            PROCESSED_DIR / "gnps_usable_metadata.csv",
        ],
    },
    {
        "num": 2,
        "name": "Prefilter MoNA candidates by InChIKey",
        "script": "02_filter_mona.py",
        "requires": [MONA_RAW, PROCESSED_DIR / "gnps_usable_metadata.csv"],
        "outputs": [
            PROCESSED_DIR / "mona_candidate_metadata.csv",
            PROCESSED_DIR / "mona_candidate_spectra.jsonl",
        ],
    },
    {
        "num": 3,
        "name": "Validate MoNA adducts",
        "script": "03_validate_mona.py",
        "requires": [PROCESSED_DIR / "mona_candidate_metadata.csv"],
        "outputs": [
            PROCESSED_DIR / "mona_validated_metadata.csv",
            PROCESSED_DIR / "mona_usable_metadata.csv",
        ],
    },
    {
        "num": 4,
        "name": "Generate GNPS-MoNA pairs + precursor QC",
        "script": "04_generate_pairs.py",
        "requires": [
            PROCESSED_DIR / "gnps_usable_metadata.csv",
            PROCESSED_DIR / "mona_usable_metadata.csv",
        ],
        "outputs": [
            PROCESSED_DIR / "gnps_mona_pairs_all.csv",
            PROCESSED_DIR / "gnps_mona_pairs_final.csv",
        ],
    },
    {
        "num": 5,
        "name": "Extract matched GNPS MS/MS peaks",
        "script": "05_extract_gnps_peaks.py",
        "requires": [PROCESSED_DIR / "gnps_mona_pairs_final.csv"],
        "outputs": [
            PROCESSED_DIR / "gnps_matched_spectra.jsonl",
            PROCESSED_DIR / "gnps_peak_missing.csv",
        ],
        # This script is itself resume-safe. Do not skip solely because the JSONL exists.
        "resume_safe": True,
    },
    {
        "num": 6,
        "name": "Calculate full cosine similarity",
        "script": "06_similarity.py",
        "requires": [
            PROCESSED_DIR / "gnps_mona_pairs_final.csv",
            PROCESSED_DIR / "gnps_matched_spectra.jsonl",
            PROCESSED_DIR / "mona_candidate_spectra.jsonl",
        ],
        "outputs": [PROCESSED_DIR / "similarity_full.csv"],
        # This script resumes from completed pair_id values.
        "resume_safe": True,
    },
    {
        "num": 7,
        "name": "Build compound-level similarity summaries",
        "script": "07_analyze_similarity.py",
        "requires": [
            PROCESSED_DIR / "gnps_mona_pairs_final.csv",
            PROCESSED_DIR / "similarity_full.csv",
        ],
        "outputs": [
            PROCESSED_DIR / "similarity_with_metadata.csv",
            PROCESSED_DIR / "similarity_compound_summary.csv",
        ],
    },
    {
        "num": 8,
        "name": "Analyze adduct / precursor / peak-count conditions",
        "script": "08_condition_analysis.py",
        "requires": [PROCESSED_DIR / "similarity_with_metadata.csv"],
        "outputs": [
            PROCESSED_DIR / "condition_analysis" / "adduct_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "precursor_diff_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "peak_ratio_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "similarity_group_summary.csv",
        ],
    },
    {
        "num": 9,
        "name": "Analyze relative fragment size",
        "script": "09_fragment_size_analysis.py",
        "requires": [
            PROCESSED_DIR / "similarity_with_metadata.csv",
            PROCESSED_DIR / "gnps_matched_spectra.jsonl",
            PROCESSED_DIR / "mona_candidate_spectra.jsonl",
        ],
        "outputs": [
            PROCESSED_DIR / "fragment_size_similarity.csv",
            PROCESSED_DIR / "fragment_size_summary.csv",
            PROCESSED_DIR / "fragment_size_compound_summary.csv",
        ],
    },
    {
        "num": 10,
        "name": "Collect method-validation metrics",
        "script": "10_method_validation.py",
        "requires": [
            PROCESSED_DIR / "similarity_with_metadata.csv",
            PROCESSED_DIR / "similarity_compound_summary.csv",
        ],
        "outputs": [PROCESSED_DIR / "method_validation_summary.csv"],
    },
    {
        "num": 11,
        "name": "Create final figures",
        "script": "11_visualization.py",
        "requires": [
            PROCESSED_DIR / "similarity_compound_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "adduct_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "peak_ratio_summary.csv",
            PROCESSED_DIR / "condition_analysis" / "precursor_diff_summary.csv",
            PROCESSED_DIR / "fragment_size_compound_summary.csv",
        ],
        "outputs": [
            RESULTS_DIR / "figures" / "01_compound_similarity_distribution.png",
            RESULTS_DIR / "figures" / "02_all_vs_robust.png",
            RESULTS_DIR / "figures" / "03_adduct_similarity.png",
            RESULTS_DIR / "figures" / "04_peak_count_ratio.png",
            RESULTS_DIR / "figures" / "05_precursor_difference.png",
            RESULTS_DIR / "figures" / "06_fragment_size_similarity.png",
        ],
    },
]


def file_ready(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def check_python_dependencies() -> None:
    required = ["numpy", "pandas", "requests", "ijson", "tqdm", "rdkit", "matplotlib"]
    missing = []
    for package in required:
        try:
            __import__(package)
        except ImportError:
            missing.append(package)
    if missing:
        raise SystemExit(
            "Missing Python packages: " + ", ".join(missing) + "\n"
            "Install the project requirements in the active environment before running the pipeline."
        )


def validate_project() -> None:
    if not SRC_DIR.exists():
        raise SystemExit(f"src directory not found: {SRC_DIR}")
    if not MONA_RAW.exists():
        raise SystemExit(
            "MoNA raw file was not found.\n"
            f"Expected: {MONA_RAW}\n"
            "Place the downloaded LC-MS/MS Positive JSON at this exact path, "
            "or rename it to MoNA_LC-MS-MS_Positive_Mode.json."
        )
    for step in STEPS:
        script = SRC_DIR / step["script"]
        if not script.exists():
            raise SystemExit(f"Missing pipeline script: {script}")


def run_step(step: dict, python_exe: str, log_dir: Path, resume: bool) -> None:
    num = step["num"]
    name = step["name"]
    script = SRC_DIR / step["script"]

    missing_inputs = [p for p in step["requires"] if not file_ready(p)]
    if missing_inputs:
        missing_text = "\n".join(f"  - {p}" for p in missing_inputs)
        raise RuntimeError(f"Step {num} cannot start; required input(s) missing:\n{missing_text}")

    outputs_ready = bool(step["outputs"]) and all(file_ready(p) for p in step["outputs"])
    if resume and outputs_ready and not step.get("resume_safe", False):
        print(f"\n[{num:02d}/11] SKIP: {name}")
        print("      Existing non-empty outputs found (--resume).")
        return

    print("\n" + "=" * 78)
    print(f"[{num:02d}/11] {name}")
    print(f"Script: {script.name}")
    if resume and step.get("resume_safe", False):
        print("Mode: resume-safe script; existing partial output will be reused.")
    print("=" * 78)

    log_path = log_dir / f"{num:02d}_{script.stem}.log"
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"

    with open(log_path, "w", encoding="utf-8") as log:
        process = subprocess.Popen(
            [python_exe, "-u", str(script)],
            cwd=PROJECT_ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
            env=env,
        )
        assert process.stdout is not None
        for line in process.stdout:
            print(line, end="")
            log.write(line)
            log.flush()
        returncode = process.wait()

    if returncode != 0:
        raise RuntimeError(
            f"Step {num} failed with exit code {returncode}.\nLog: {log_path}"
        )

    missing_outputs = [p for p in step["outputs"] if not file_ready(p)]
    if missing_outputs:
        # Some steps can legitimately create an empty CSV (e.g. no missing GNPS IDs).
        # Existence is sufficient for those small audit files.
        truly_missing = [p for p in missing_outputs if not p.exists()]
        if truly_missing:
            text = "\n".join(f"  - {p}" for p in truly_missing)
            raise RuntimeError(f"Step {num} finished but expected output(s) were not created:\n{text}")

    print(f"[{num:02d}/11] DONE")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the final GNPS-MoNA MS/MS reproducibility pipeline end-to-end."
    )
    parser.add_argument("--start", type=int, default=1, choices=range(1, 12), metavar="1-11")
    parser.add_argument("--stop", type=int, default=11, choices=range(1, 12), metavar="1-11")
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Skip completed non-resumable steps and let steps 5-6 reuse partial outputs.",
    )
    parser.add_argument(
        "--python",
        default=sys.executable,
        help="Python executable used for child scripts (default: current interpreter).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.start > args.stop:
        raise SystemExit("--start must be <= --stop")

    check_python_dependencies()
    validate_project()

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    LOG_ROOT.mkdir(parents=True, exist_ok=True)

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_dir = LOG_ROOT / f"pipeline_{stamp}"
    log_dir.mkdir(parents=True, exist_ok=True)

    print("GNPS-MoNA MS/MS reproducibility pipeline")
    print(f"Project root : {PROJECT_ROOT}")
    print(f"Python       : {args.python}")
    print(f"MoNA raw     : {MONA_RAW}")
    print(f"Steps        : {args.start} -> {args.stop}")
    print(f"Resume       : {args.resume}")
    print(f"Logs         : {log_dir}")

    selected = [s for s in STEPS if args.start <= s["num"] <= args.stop]
    for step in selected:
        try:
            run_step(step, args.python, log_dir, args.resume)
        except KeyboardInterrupt:
            raise SystemExit("\nPipeline interrupted by user. Re-run with --resume to continue.")
        except Exception as exc:
            print("\nPIPELINE STOPPED")
            print(str(exc))
            raise SystemExit(1)

    print("\n" + "=" * 78)
    print("PIPELINE COMPLETE")
    print(f"Final figures: {RESULTS_DIR / 'figures'}")
    print(f"Validation summary: {PROCESSED_DIR / 'method_validation_summary.csv'}")
    print(f"Logs: {log_dir}")
    print("=" * 78)


if __name__ == "__main__":
    main()

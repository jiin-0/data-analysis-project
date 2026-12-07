from __future__ import annotations

from pathlib import Path
import json
import math
from typing import Iterable

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors

# -----------------------------
# Project paths
# -----------------------------
SRC_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SRC_DIR.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results"
PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# -----------------------------
# Mass constants / adducts
# -----------------------------
PPM_TOLERANCE = 20
PROTON = 1.007276466621
NA = 22.989218
K = 38.963158
NH4 = 18.033823

ADDUCT_CANDIDATES = [
    "[M+H]+",
    "[M+Na]+",
    "[M+K]+",
    "[M+NH4]+",
    "[2M+H]+",
    "[2M+Na]+",
    "[2M+K]+",
    "[M+2H]2+",
    "[M+H+Na]2+",
]

# -----------------------------
# Spectrum preprocessing defaults
# -----------------------------
MZ_TOLERANCE = 0.02
NOISE_THRESHOLD = 0.01
PRECURSOR_WINDOW = 1.5
MIN_PEAKS = 5
MAX_PEAKS = 200


def clean_text(x):
    if x is None:
        return None
    x = str(x).strip()
    if x.lower() in {"", "none", "null", "n/a", "na", "nan"}:
        return None
    return x


def valid_inchikey(x) -> bool:
    x = clean_text(x)
    return bool(x and len(x) == 27 and x[14] == "-" and x[25] == "-")


def normalize_adduct(x):
    x = clean_text(x)
    if x is None:
        return None
    x = x.replace(" ", "")
    mapping = {
        "M+H": "[M+H]+", "[M+H]": "[M+H]+", "[M+H]+": "[M+H]+",
        "M+Na": "[M+Na]+", "[M+Na]": "[M+Na]+", "[M+Na]+": "[M+Na]+",
        "M+K": "[M+K]+", "[M+K]": "[M+K]+", "[M+K]+": "[M+K]+",
        "M+NH4": "[M+NH4]+", "[M+NH4]": "[M+NH4]+", "[M+NH4]+": "[M+NH4]+",
        "2M+H": "[2M+H]+", "[2M+H]": "[2M+H]+", "[2M+H]+": "[2M+H]+",
        "2M+Na": "[2M+Na]+", "[2M+Na]": "[2M+Na]+", "[2M+Na]+": "[2M+Na]+", "M2+Na": "[2M+Na]+",
        "2M+K": "[2M+K]+", "[2M+K]": "[2M+K]+", "[2M+K]+": "[2M+K]+",
        "M+2H": "[M+2H]2+", "M+2H]": "[M+2H]2+", "[M+2H]": "[M+2H]2+", "[M+2H]2+": "[M+2H]2+",
        "M+H+Na": "[M+H+Na]2+", "[M+H+Na]": "[M+H+Na]2+", "[M+H+Na]2+": "[M+H+Na]2+",
        "Unknown": None, "unknown": None,
    }
    return mapping.get(x, x)


def theoretical_mz(neutral_mass, adduct):
    if neutral_mass is None or not np.isfinite(neutral_mass):
        return None
    formulas = {
        "[M+H]+": neutral_mass + PROTON,
        "[M+Na]+": neutral_mass + NA,
        "[M+K]+": neutral_mass + K,
        "[M+NH4]+": neutral_mass + NH4,
        "[2M+H]+": 2 * neutral_mass + PROTON,
        "[2M+Na]+": 2 * neutral_mass + NA,
        "[2M+K]+": 2 * neutral_mass + K,
        "[M+2H]2+": (neutral_mass + 2 * PROTON) / 2,
        "[M+H+Na]2+": (neutral_mass + PROTON + NA) / 2,
    }
    return formulas.get(adduct)


def ppm_error(observed, theoretical):
    if observed is None or theoretical in {None, 0}:
        return None
    try:
        observed = float(observed)
        theoretical = float(theoretical)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(observed) or not np.isfinite(theoretical) or theoretical == 0:
        return None
    return abs(observed - theoretical) / theoretical * 1_000_000


def validate_adduct(neutral_mass, precursor_mz, reported_adduct, ppm_tolerance=PPM_TOLERANCE):
    try:
        neutral_mass = float(neutral_mass)
        precursor_mz = float(precursor_mz)
    except (TypeError, ValueError):
        return {
            "validated_adduct": None,
            "validated_mz": None,
            "adduct_ppm_error": None,
            "adduct_status": "cannot_validate",
        }

    if not np.isfinite(neutral_mass) or not np.isfinite(precursor_mz):
        return {
            "validated_adduct": None,
            "validated_mz": None,
            "adduct_ppm_error": None,
            "adduct_status": "cannot_validate",
        }

    candidates = []
    for adduct in ADDUCT_CANDIDATES:
        theo = theoretical_mz(neutral_mass, adduct)
        err = ppm_error(precursor_mz, theo)
        if err is not None:
            candidates.append((adduct, theo, err))

    if not candidates:
        return {
            "validated_adduct": None,
            "validated_mz": None,
            "adduct_ppm_error": None,
            "adduct_status": "cannot_validate",
        }

    best_adduct, best_mz, best_ppm = min(candidates, key=lambda x: x[2])
    if best_ppm > ppm_tolerance:
        status = "no_match"
    elif normalize_adduct(reported_adduct) == best_adduct:
        status = "match"
    else:
        status = "corrected"

    return {
        "validated_adduct": best_adduct if status in {"match", "corrected"} else None,
        "validated_mz": best_mz,
        "adduct_ppm_error": best_ppm,
        "adduct_status": status,
    }


def mol_from_structure(inchi=None, smiles=None):
    inchi = clean_text(inchi)
    smiles = clean_text(smiles)
    mol = None
    if inchi and inchi.startswith("InChI="):
        try:
            with rdBase.BlockLogs():
                mol = Chem.MolFromInchi(inchi)
        except Exception:
            mol = None
    if mol is None and smiles:
        try:
            with rdBase.BlockLogs():
                mol = Chem.MolFromSmiles(smiles)
        except Exception:
            mol = None
    return mol


def structure_info(inchi=None, smiles=None):
    mol = mol_from_structure(inchi, smiles)
    if mol is None:
        return None, None
    try:
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        inchikey = None
    try:
        mass = Descriptors.ExactMolWt(mol)
    except Exception:
        mass = None
    return inchikey, mass


def metadata_to_dict(metadata):
    result = {}
    for item in metadata or []:
        if not isinstance(item, dict):
            continue
        name = clean_text(item.get("name"))
        value = clean_text(item.get("value"))
        if name is not None:
            result[name.lower()] = value
    return result


def parse_peaks(peaks):
    if peaks is None:
        return []
    if isinstance(peaks, list):
        out = []
        for p in peaks:
            if isinstance(p, (list, tuple)) and len(p) >= 2:
                try:
                    out.append((float(p[0]), float(p[1])))
                except (TypeError, ValueError):
                    pass
        return out
    if isinstance(peaks, str):
        out = []
        for token in peaks.replace("\n", " ").split():
            if ":" not in token:
                continue
            try:
                mz, intensity = token.split(":", 1)
                out.append((float(mz), float(intensity)))
            except ValueError:
                pass
        return out
    return []


def preprocess_spectrum(
    peaks,
    precursor_mz=None,
    noise_threshold=NOISE_THRESHOLD,
    precursor_window=PRECURSOR_WINDOW,
    max_peaks=MAX_PEAKS,
):
    if peaks is None:
        return np.empty((0, 2))
    arr = np.asarray(peaks, dtype=float)
    if arr.ndim != 2 or arr.shape[1] < 2:
        return np.empty((0, 2))
    mz = arr[:, 0]
    intensity = arr[:, 1]
    mask = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity > 0)
    mz, intensity = mz[mask], intensity[mask]
    if len(mz) == 0:
        return np.empty((0, 2))

    try:
        precursor_mz = float(precursor_mz)
    except (TypeError, ValueError):
        precursor_mz = np.nan
    if np.isfinite(precursor_mz):
        keep = np.abs(mz - precursor_mz) > precursor_window
        mz, intensity = mz[keep], intensity[keep]
    if len(mz) == 0:
        return np.empty((0, 2))

    rel = intensity / intensity.max()
    keep = rel >= noise_threshold
    mz, rel = mz[keep], rel[keep]
    if len(mz) == 0:
        return np.empty((0, 2))

    if len(mz) > max_peaks:
        idx = np.argsort(rel)[-max_peaks:]
        mz, rel = mz[idx], rel[idx]

    weights = np.sqrt(rel)
    norm = np.linalg.norm(weights)
    if norm == 0:
        return np.empty((0, 2))
    weights = weights / norm
    order = np.argsort(mz)
    return np.column_stack((mz[order], weights[order]))


def cosine_similarity(spectrum_a, spectrum_b, tolerance=MZ_TOLERANCE, min_peaks=MIN_PEAKS):
    if len(spectrum_a) < min_peaks or len(spectrum_b) < min_peaks:
        return np.nan, 0
    mz_a, int_a = spectrum_a[:, 0], spectrum_a[:, 1]
    mz_b, int_b = spectrum_b[:, 0], spectrum_b[:, 1]
    used_b = np.zeros(len(mz_b), dtype=bool)
    score = 0.0
    matched = 0
    for i in range(len(mz_a)):
        left = np.searchsorted(mz_b, mz_a[i] - tolerance, side="left")
        right = np.searchsorted(mz_b, mz_a[i] + tolerance, side="right")
        if left >= right:
            continue
        candidates = np.arange(left, right)
        candidates = candidates[~used_b[candidates]]
        if len(candidates) == 0:
            continue
        best = candidates[np.argmin(np.abs(mz_b[candidates] - mz_a[i]))]
        score += int_a[i] * int_b[best]
        used_b[best] = True
        matched += 1
    return float(score), matched


def load_jsonl_spectra(file_path: Path, target_ids: Iterable[str]):
    target_ids = {str(x) for x in target_ids}
    spectra = {}
    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            sid = record.get("spectrum_id") or record.get("id")
            if sid is None:
                continue
            sid = str(sid)
            if sid not in target_ids:
                continue
            field = record.get("peaks")
            if field is None:
                field = record.get("spectrum")
            if field is None:
                field = record.get("peaks_json")
            parsed = parse_peaks(field)
            if parsed:
                spectra[sid] = parsed
            if len(spectra) == len(target_ids):
                break
    return spectra

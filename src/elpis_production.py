"""The frozen 644-column F1–F11 feature transform and native kernel."""

import ctypes
import hashlib
import json
import os
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PRODUCTION_REFERENCE = Path(os.environ["MRD_ELPIS_REFERENCE"]) if "MRD_ELPIS_REFERENCE" in os.environ else None
SIDES = ("endpoint", "background")
LENGTHS = ("100-149", "150-220")
BASES = "ACGT"


def column_names():
    names = []
    for side in SIDES:
        names.extend(f"{side}:{length}:{a}|{b}:F{f}" for length in LENGTHS
                     for a in BASES for b in BASES for f in range(1, 11))
        names.extend(f"{side}:{length}:N|CG:F11" for length in LENGTHS)
    return names


def features(counts):
    """Production formula. Input axes are length, side, 3-mer and moment."""
    cpg = counts[:, :, (np.arange(64) & 15) == 6, :].sum(axis=2)
    pooled = counts.reshape(2, 2, 16, 4, 17).sum(axis=3)
    n, s, q, m3, m2, m1, p1, sq, narrow, rc, rn, ht, pt, *_ = np.moveaxis(pooled, -1, 0)
    denom = np.maximum(n, 1)
    mean = (m1 + p1) / (200 * denom)

    def logodds(a, b):
        return np.log(a + .5) - np.log(b - a + .5)

    values = np.stack((
        logodds(s, n),
        (m1 + p1 - m3 - m2) / (200 * denom),
        np.where(s > 0, logodds(q, s), np.nan),
        mean,
        narrow / (100 * denom),
        rc / (100 * denom),
        rn / (100 * denom),
        ht / (100 * denom),
        pt / (200 * denom),
        np.sqrt(np.maximum(0, sq / (40000 * denom) - mean**2)),
    ), axis=-1)
    values[n < 100] = np.nan
    cpg_n = cpg[..., 0]
    f11 = np.where(cpg_n >= 100, cpg[..., 13] / (100 * np.maximum(cpg_n, 1)), np.nan)
    return np.concatenate((values.transpose(1, 0, 2, 3).reshape(2, 320), f11.T), axis=1).astype(np.float32).ravel()


class Extractor:
    def __init__(self, reference, kernel=HERE.parent / "build/elpis_single_kernel.so"):
        if reference is None:
            raise ValueError("Set MRD_ELPIS_REFERENCE to the verified packed reference directory")
        manifest = json.loads((reference / "manifest.json").read_text())
        lookup_path = reference / "lookup.npy"
        if (manifest.get("near_offsets") != [0, -20, -10, 10, 20]
                or manifest.get("length") != list(LENGTHS)
                or hashlib.sha256(lookup_path.read_bytes()).hexdigest() != manifest.get("lookup_sha")):
            raise ValueError("Reference manifest or lookup differs from the production layout")
        self.lookup = np.load(lookup_path, allow_pickle=False)
        if self.lookup.shape != (65536, 17) or self.lookup.dtype != np.int32:
            raise ValueError("Expected the production 65,536 × 17 int32 lookup")
        self.refs = [np.load(reference / f"chr{i}.npy", mmap_mode="r", allow_pickle=False)
                     for i in range(1, 23)]
        if any(r.ndim != 1 or r.dtype != np.uint8 for r in self.refs):
            raise ValueError("Expected 22 packed uint8 autosomes")
        if not kernel.is_file():
            raise FileNotFoundError(f"Build the extractor first with {HERE.parent / 'scripts/build-extractor.sh'}")
        self.library = ctypes.CDLL(str(kernel.resolve()))
        self.count = self.library.mgw644_count
        p, i = ctypes.c_void_p, ctypes.c_int
        self.count.argtypes = [p, i, p, p, i, p, p]
        self.count.restype = None

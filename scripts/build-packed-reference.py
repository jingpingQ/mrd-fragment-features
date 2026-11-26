#!/usr/bin/env python3
"""Recreate the frozen ELPIS chromosome arrays from indexed hs37d5 and a private patch."""

import argparse
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from reference_io import Reference


def write_chromosome(reference, chromosome, patch, checks, output):
    name = str(chromosome)
    length, offset, width, step = reference.index[chromosome]
    if length != checks["length"]:
        raise ValueError(f"Autosome {name} length differs")
    if (patch.ndim != 2 or patch.shape[1] != 3
            or np.any(patch[:, 0] >= patch[:, 1])
            or np.any(patch[:, 1] > length)
            or np.any(patch[1:, 0] < patch[:-1, 1])
            or np.any(patch[:, 2] > 255)):
        raise ValueError(f"Invalid packed-reference patch for autosome {name}")
    ref = np.lib.format.open_memmap(output / f"chr{name}.npy", mode="w+",
                                   dtype=np.uint8, shape=(length,))
    raw_hash = hashlib.sha256()
    packed_hash = hashlib.sha256()
    for start in range(0, length, 4_000_000):
        end = min(length, start + 4_000_000)
        first = offset + start // width * step + start % width
        last = offset + (end - 1) // width * step + (end - 1) % width + 1
        block = reference.sequence[first:last].tobytes().replace(b"\r", b"").replace(b"\n", b"")
        if len(block) != end - start:
            raise ValueError(f"FASTA index disagrees with array at autosome {name}")
        values = reference.nucleotides[np.frombuffer(block, dtype=np.uint8)]
        raw_hash.update(values)
        low = np.searchsorted(patch[:, 1], start, side="right")
        high = np.searchsorted(patch[:, 0], end, side="left")
        for left, right, xor in patch[low:high]:
            values[max(int(left), start) - start:min(int(right), end) - start] ^= np.uint8(xor)
        ref[start:end] = values
        packed_hash.update(values)
    if raw_hash.hexdigest() != checks["base_sha256"] or packed_hash.hexdigest() != checks["sha256"]:
        raise ValueError(f"Frozen reference checksums differ for autosome {name}")
    ref.flush()
    print(f"Autosome {name}: exact packed SHA-256 match", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("fasta", "patch-directory", "output"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    checks = json.loads((args.patch_directory / "packed-reference-sha256.json").read_text())
    reference = Reference(args.fasta)
    os.umask(0o077)
    stage = args.output.with_name(args.output.name + ".part")
    if args.output.exists():
        raise FileExistsError(args.output)
    stage.mkdir(parents=True, exist_ok=False)
    with np.load(args.patch_directory / "packed-reference-delta.npz", allow_pickle=False) as patch:
        for chromosome in range(1, 23):
            key = str(chromosome)
            write_chromosome(reference, chromosome, patch[key], checks[key], stage)
    for name in ("lookup.npy", "manifest.json", "packed-reference-sha256.json"):
        shutil.copyfile(args.patch_directory / name, stage / name)
    stage.rename(args.output)


if __name__ == "__main__":
    main()

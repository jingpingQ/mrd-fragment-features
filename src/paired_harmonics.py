"""Score ELPIS paired-end 10.4 bp harmonics from frozen channel histograms."""

import csv
import sys
from pathlib import Path

import numpy as np


def main():
    run, sample = Path(sys.argv[1]), sys.argv[2]
    pairs = [(i, j) for i in range(8) for j in range(i, 8)]
    channel = {(i, j): k for k, (i, j) in enumerate(pairs)}
    mapping = []
    for q in range(256):
        left, right = q // 16, q % 16
        i = ((left // 4) % 2) * 4 + left % 4
        j = ((right // 4) % 2) * 4 + right % 4
        mapping.append(channel[min(i, j), max(i, j)])
    mapping = np.asarray(mapping)
    with np.load(run / "paired" / f"both_{sample}.npz") as archive:
        hist = archive["hist"]
    out = run / "results" / sample / "elp_pair_harmonic.tsv"
    with out.open("w", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(("region", "length", "channel", "pairs", "amplitude"))
        for region_id, region in enumerate(("panel", "offtarget")):
            for start, stop in ((100, 149), (150, 220)):
                lengths = np.arange(start, stop + 1)
                centered = lengths - lengths.mean()
                angles = 2 * np.pi * lengths / 10.4
                basis = np.column_stack((np.ones(len(lengths)), centered, centered**2,
                                         np.sin(angles), np.cos(angles)))
                counts = hist[region_id, :, start - 100:stop - 99].sum((0, 3), dtype=np.int64)
                for k, (i, j) in enumerate(pairs):
                    n = counts[:, mapping == k].sum(1)
                    valid = n >= 100
                    amplitude = "NA"
                    if valid.sum() >= int(np.ceil(len(lengths) * .9)):
                        response = np.log((n + .5) / (n + .5).sum())
                        fit = np.linalg.lstsq(basis[valid], response[valid], rcond=None)[0]
                        amplitude = np.hypot(fit[-2], fit[-1])
                    writer.writerow((region, f"{start}-{stop}", f"{i}:{j}",
                                     n.sum(), amplitude))


if __name__ == "__main__":
    main()

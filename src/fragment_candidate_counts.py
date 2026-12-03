"""Count each candidate fragment once per region, with separate coverage diagnostics."""

import csv
import os
import sys
from collections import defaultdict
from functools import partial
from pathlib import Path

import numpy as np

from geometry import Mask, read_bed, subtract, union
from reference_io import fasta_index


def best_bait(baits, start, end):
    """Assign the bait with the greatest overlap. Coordinate order breaks ties."""
    if not len(baits):
        return np.full(len(start), -1, dtype=np.int64)
    left, right = np.asarray(baits).T
    first = np.searchsorted(np.maximum.accumulate(right), start, side="right")
    stop = np.searchsorted(left, end)
    winner = np.full(len(start), -1, dtype=np.int64)
    best = np.zeros(len(start), dtype=np.int64)
    active = np.flatnonzero(first < stop)
    for offset in range(int(np.max(stop - first, initial=0))):
        index = first[active] + offset
        size = np.minimum(end[active], right[index]) - np.maximum(start[active], left[index])
        improved = size > best[active]
        winner[active[improved]] = index[improved]
        best[active[improved]] = size[improved]
        active = active[index + 1 < stop[active]]
    return winner


def nearest_bait_distance(targets, midpoint):
    if not targets:
        return np.full(len(midpoint), np.inf)
    left, right = np.asarray(targets).T
    preceding = np.searchsorted(left, midpoint, side="right") - 1
    previous = np.where(preceding >= 0, np.maximum(0, midpoint - right[preceding] + 1), np.inf)
    following = preceding + 1
    upcoming = np.where(following < len(left), left[np.minimum(following, len(left) - 1)] - midpoint, np.inf)
    return np.minimum(previous, upcoming)


def band_counts(indices, short, count):
    return np.bincount(indices[short], minlength=count), np.bincount(indices[~short], minlength=count)


def write_table(path, columns, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        writer.writerows(rows)


def main(resources, run, sample, panel, padding):
    lengths = {c: row[0] for c, row in fasta_index(Path(os.environ["MRD_FASTA"])).items()}
    reference = resources / "references"
    load_bed = partial(read_bed, lengths=lengths)
    version = {"v2": "v2.1.0", "v3": "v3.0.0"}[panel]
    bait = load_bed(reference / f"MRDULTRA_{version}.panel.raw.bed")
    gaps = load_bed(reference / "gaps.hg19.bed")
    filters = load_bed(reference / "filters.hg19.bed")
    windows = defaultdict(list)
    with (run / "method_ref/delfi_genome_windows.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            windows[int(row["chrom"])].append(row)
    coordinates = run / "coords" / sample
    fragments = np.memmap(coordinates / "fragments.bin", mode="r", dtype="<u4").reshape(-1, 2)
    mates = np.memmap(coordinates / "mates.bin", mode="r", dtype="u1").reshape(-1, 4)
    codes = fragments[:, 1] >> 8
    breaks = np.r_[0, np.flatnonzero(codes[1:] != codes[:-1]) + 1, len(codes)]
    slices = {int(codes[a]): slice(a, b) for a, b in zip(breaks[:-1], breaks[1:])}
    if len(fragments) != len(mates) or sum(s.stop - s.start for s in slices.values()) != len(fragments):
        raise ValueError("Invalid coordinate sidecars")

    distance_limits = np.array(sorted({0, 150, 300, 500, 1000, 2000, 5000, 10000, padding}))
    distance_support = np.zeros((len(distance_limits) + 1, 3), dtype=np.int64)
    ratios, readstarts = [], []
    for chromosome, size in sorted(lengths.items()):
        baits = sorted(set(bait[chromosome]))
        targets = union(baits)
        blocked = union(filters[chromosome] + gaps[chromosome])

        def expanded(distance):
            return union((max(0, a - distance), min(size, b + distance)) for a, b in targets)

        padded = expanded(padding)
        accessible = Mask(subtract([(0, size)], union(blocked + padded)))
        region = slices.get(chromosome, slice(0, 0))
        records = fragments[region]
        starts = records[:, 0].astype(np.int64)
        sizes = records[:, 1] & 255
        ends = starts + sizes
        good = ~Mask(blocked).overlap(starts, ends)
        starts, ends, sizes = starts[good], ends[good], sizes[good]
        midpoints = starts + sizes // 2
        short = sizes < 150

        by_distance = np.searchsorted(distance_limits, nearest_bait_distance(targets, midpoints))
        distance_support[:, 1:] += np.column_stack(band_counts(by_distance, short, len(distance_support)))
        cumulative = [sum(b - a for a, b in subtract(expanded(d), blocked)) for d in distance_limits]
        distance_support[:, 0] += np.diff([0, *cumulative, size - sum(b - a for a, b in blocked)])

        # Only fragments touching the panel enter the bait assignment search.
        on = Mask(targets).overlap(starts, ends)
        assigned = best_bait(baits, starts[on], ends[on])
        s, l = band_counts(assigned, short[on], len(baits))
        target_mask = Mask(subtract(targets, blocked))
        ratios.extend(("panel", chromosome, a, b, str(chromosome), int(callable_bases), ss, ll)
                      for (a, b), callable_bases, ss, ll in zip(
                          baits, [target_mask.coverage(a, b) for a, b in baits], s, l))

        off = ~Mask(padded).overlap(starts, ends)
        off_mid = midpoints[off]
        ordered_windows = windows[chromosome]
        left = np.asarray([int(row["start0"]) for row in ordered_windows], dtype=np.int64)
        right = np.asarray([int(row["end0"]) for row in ordered_windows], dtype=np.int64)
        if len(left):
            idx = np.searchsorted(right, off_mid, side="right")
            keep = (idx < len(left)) & (off_mid >= left[np.minimum(idx, len(left) - 1)])
            s, l = band_counts(idx[keep], short[off][keep], len(left))
            groups = [f"{row['arm']}.{row['telomere_group']}" if int(row["telomere_group"]) else ""
                      for row in ordered_windows]
            ratios.extend(("offtarget", chromosome, a, b, group, exposure, ss, ll)
                          for a, b, group, exposure, ss, ll in zip(left, right, groups, accessible.coverage(left, right), s, l))

        bins = np.arange(0, size, 1_000_000)
        stops = np.minimum(size, bins + 1_000_000)
        mate_start = starts[off, None] + mates[region, :2][good][off]
        s, l = band_counts(mate_start.ravel() // 1_000_000, np.repeat(short[off], 2), len(bins))
        readstarts.extend((chromosome, a, b, bases, ss, ll)
                          for a, b, bases, ss, ll in zip(bins, stops, accessible.coverage(bins, stops), s, l))

    output = run / "results" / sample / "candidates"
    output.mkdir(exist_ok=True)
    coords = ("chrom", "start0", "end0")
    write_table(output / "length_counts.tsv", ("region", *coords, "group", "callable_bases", "short", "long"), ratios)
    write_table(output / "offtarget_readstarts.tsv",
                (*coords, "callable_bases", "readstarts_100_149", "readstarts_150_220"), readstarts)
    write_table(output / "bait_distance_qc.tsv", ("distance_max", "callable_bases", "short", "long"),
                zip([*distance_limits, "inf"], *distance_support.T))


if __name__ == "__main__":
    resources, run, sample, panel, padding = sys.argv[1:]
    main(Path(resources), Path(run), sample, panel, int(padding))

"""Use callable reference GC to estimate a within-sample length-ratio trend."""

import hashlib
from functools import partial

import numpy as np

from geometry import Mask, read_bed, subtract, union
from reference_io import Reference, fasta_index


def gc_for_layout(fasta, resources, panel, geometry, sites):
    reference = Reference(fasta)
    resources = resources / "references"
    version = {"v2": "v2.1.0", "v3": "v3.0.0"}[panel]
    paths = {"bait": resources / f"MRDULTRA_{version}.panel.raw.bed"}
    for name in ("filters.hg19.bed", "gaps.hg19.bed", "hs37d5.fa.fai"):
        paths[f"references/{name}"] = resources / name
    for name, path in paths.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != geometry["reference_sha256"][name]:
            raise ValueError(f"{path}: resource differs from candidate extraction")
    index = fasta_index(resources / "hs37d5.fa")
    if reference.lengths != {c: row[0] for c, row in index.items()}:
        raise ValueError("GC FASTA lengths differ from the extraction reference")

    load_bed = partial(read_bed, lengths=reference.lengths)
    bait = load_bed(paths["bait"])
    filters = load_bed(paths["references/filters.hg19.bed"])
    gaps = load_bed(paths["references/gaps.hg19.bed"])
    masks = {}
    for chrom, length in reference.lengths.items():
        targets = union(bait[chrom])
        blocked = union(filters[chrom] + gaps[chrom])
        padding = geometry["padding"]
        padded = union((max(0, a - padding), min(length, b + padding)) for a, b in targets)
        masks["panel", chrom] = Mask(subtract(targets, blocked))
        masks["offtarget", chrom] = Mask(subtract([(0, length)], union(blocked + padded)))

    result = {}
    for region, chrom, start, end, _, exposure, _, _ in sites:
        c, a, b = int(chrom), int(start), int(end)
        mask = masks[region, c]
        if mask.coverage(a, b) != exposure:
            raise ValueError(f"Callable bases differ from extraction for {region}/{chrom}:{start}-{end}")
        result[region, chrom, start, end] = callable_gc(reference, c, a, b, mask)
    return result


def callable_gc(reference, chrom, start, end, mask):
    _, offset, line_bases, line_bytes = reference.index[chrom]
    gc = called = 0
    first = np.searchsorted(mask.b, start, side="right")
    stop = np.searchsorted(mask.a, end, side="left")
    for left, right in zip(mask.a[first:stop], mask.b[first:stop]):
        a, b = max(start, left), min(end, right) - 1
        start_byte = offset + a // line_bases * line_bytes + a % line_bases
        end_byte = offset + b // line_bases * line_bytes + b % line_bases + 1
        bases = reference.nucleotides[reference.sequence[start_byte:end_byte]]
        gc += np.count_nonzero((bases == 1) | (bases == 2))
        called += np.count_nonzero(bases < 4)
    return gc / called if called else np.nan


def corrected_expectation(gc, short, long, expected, min_fragments, prior_fragments):
    """Fit one trend per sample and region, preserving its pooled expected fraction."""
    depth = short + long
    known = np.isfinite(gc)
    use = known & (depth >= min_fragments)
    if np.any((depth > 0) & ~known) or np.count_nonzero(use) < 40:
        return None
    lo, hi = np.quantile(gc[use], (.05, .95))
    if hi - lo < .05:
        return None

    # Smooth site log-odds residuals with local linear fits and bounded depth weights.
    log_odds = np.log(expected / (1 - expected))
    residual = (np.log((short[use] + prior_fragments * expected[use]) /
                       (long[use] + prior_fragments * (1 - expected[use]))) - log_odds[use])
    weights = np.sqrt(np.minimum(depth[use], np.quantile(depth[use], .90)))
    points = np.clip(gc[use], lo, hi)
    grid = np.linspace(lo, hi, 51)
    bandwidth = max(.05, .35 * (hi - lo))
    trend = np.full(len(grid), np.nan)
    for i, x in enumerate(grid):
        distance = points - x
        w = weights * (1 - np.minimum(np.abs(distance) / bandwidth, 1) ** 3) ** 3
        if np.count_nonzero(w) < 10:
            continue
        total = w.sum()
        x_mean, y_mean = np.dot(w, distance) / total, np.dot(w, residual) / total
        centered = distance - x_mean
        var_x = np.dot(w, centered ** 2)
        if var_x > 1e-12:
            trend[i] = y_mean - x_mean * np.dot(w, centered * residual) / var_x
    valid = np.isfinite(trend)
    if np.count_nonzero(valid) < 10:
        return None

    adjustment = np.interp(gc, grid[valid], trend[valid])
    adjustment[~known] = 0.
    # Recenter on the probability scale. Removing a centered log-odds trend alone
    # would change the aggregate by Jensen's inequality.
    target = np.dot(depth, expected)
    lower, upper = adjustment.min(), adjustment.max()
    for _ in range(32):
        mid = (lower + upper) / 2
        adjusted = 1 / (1 + np.exp(-np.clip(log_odds + adjustment - mid, -30, 30)))
        if np.dot(depth, adjusted) > target:
            lower = mid
        else:
            upper = mid
    return adjusted

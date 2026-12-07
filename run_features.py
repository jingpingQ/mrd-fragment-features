#!/usr/bin/env python3
"""Extract fragment-coordinate features from a private sample manifest."""

import argparse
import csv
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from src.geometry import chrom

SRC = Path(__file__).resolve().parent / "src"
PANELS = {"v2": "v2.1.0", "v3": "v3.0.0"}


def read_manifest(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sample", "panel", "bam"} <= set(reader.fieldnames or ()):
            raise ValueError("Manifest requires sample, panel and bam columns")
        rows = list(reader)
    if not rows:
        raise ValueError("The manifest contains no samples")
    ids = set()
    paths = set()
    for row in rows:
        name = row["sample"]
        if not re.fullmatch(r"[A-Za-z][0-9]{1,9}", name) or name in ids:
            raise ValueError(f"Invalid or duplicate sample alias: {name}")
        if row["panel"] not in PANELS:
            raise ValueError(f"{name}: specify v2 or v3 from the sequencing manifest")
        bam = Path(row["bam"]).resolve(strict=True)
        if not bam.is_file() or bam.suffix.lower() != ".bam" or bam in paths:
            raise ValueError(f"{name}: invalid or duplicate BAM")
        ids.add(name)
        paths.add(bam)
        row["bam"] = str(bam)
    return rows


def autosomal_lengths(lines, header=False):
    lengths = {}
    for line in lines:
        columns = line.rstrip().split("\t")
        if header:
            if columns[0] != "@SQ":
                continue
            tags = dict(field.split(":", 1) for field in columns[1:] if ":" in field)
            name, length = tags["SN"], tags["LN"]
        else:
            name, length = columns[:2]
        number = chrom(name)
        if number:
            if number in lengths:
                raise ValueError(f"Duplicate autosome {number}")
            lengths[number] = int(length)
    if set(lengths) != set(range(1, 23)):
        raise ValueError("Reference must contain all 22 autosomes")
    return lengths


def verify_reference(args, rows):
    expected = autosomal_lengths((args.resources / "references/hs37d5.fa.fai").read_text().splitlines())
    actual = autosomal_lengths(Path(str(args.fasta) + ".fai").read_text().splitlines())
    if expected != actual:
        raise ValueError("The local FASTA and frozen hs37d5 autosomal lengths differ")
    for version in {r["panel"] for r in rows}:
        path = args.resources / "references" / f"MRDULTRA_{PANELS[version]}.panel.raw.bed"
        if not path.is_file():
            raise FileNotFoundError(path)
    for filename in ("references/filters.hg19.bed", "references/gaps.hg19.bed",
                     "method_ref/delfi_genome_windows.tsv", "paired/mgw.b64"):
        path = args.resources / filename
        if not path.is_file():
            raise FileNotFoundError(path)
    return expected


def candidate_geometry(args, rows):
    shared = ["references/hs37d5.fa.fai", "references/filters.hg19.bed", "references/gaps.hg19.bed",
              "method_ref/delfi_genome_windows.tsv"]
    hashes = {name: hashlib.sha256((args.resources / name).read_bytes()).hexdigest() for name in shared}
    return {
        panel: {"padding": args.offtarget_padding, "reference_sha256": {**hashes, "bait": hashlib.sha256(
            (args.resources / "references" / f"MRDULTRA_{PANELS[panel]}.panel.raw.bed").read_bytes()).hexdigest()}}
        for panel in {row["panel"] for row in rows}
    }


def run(command, env, out, err):
    with out.open("w") as stdout, err.open("a") as stderr:
        subprocess.run([str(x) for x in command], env=env, stdout=stdout,
                       stderr=stderr, check=True)


def verify_bam(row, args, expected, env, error):
    with error.open("a") as log:
        subprocess.run([args.samtools, "quickcheck", row["bam"]], env=env, stderr=log, check=True)
        header = subprocess.check_output([args.samtools, "view", "-H", row["bam"]],
                                         text=True, env=env, stderr=log).splitlines()
    if not any(line.startswith("@HD\t") and "SO:coordinate" in line.split("\t") for line in header):
        raise ValueError("BAM lacks a coordinate-sorted header")
    if autosomal_lengths(header, header=True) != expected:
        raise ValueError("BAM autosomal lengths differ from hs37d5")


def summarize(args, name):
    result = args.output / "results" / name
    delfi = result / "canonical_delfi/delfi_50x100kb_pilot.tsv"
    count = json.loads((result / "counts.json").read_text())
    with delfi.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    bins = [r for r in rows if r["boundaries"] == "MRD"]
    if len(bins) != 1008:
        raise ValueError("DELFI must provide 504 groups per region")
    support = count["region_length_fragment_readstart_gc_counts"]
    harmonic = result / "elp_pair_harmonic.tsv"
    with harmonic.open() as handle:
        channels = list(csv.DictReader(handle, delimiter="\t"))
    if len(channels) != 144:
        raise ValueError("Expected 36 harmonic channels per region and length")
    with (result / "cnv_aligned_bases_pilot.tsv").open() as handle:
        cnv = list(csv.DictReader(handle, delimiter="\t"))
    return {"panel_short": support[0][0][0], "panel_long": support[0][1][0],
            "offtarget_short": support[1][0][0], "offtarget_long": support[1][1][0],
            "fragments": count["paired_fragments"], "delfi_bins": len(bins),
            "delfi_finite_short": sum(r["short_gc_corrected"] != "NA" for r in bins),
            "delfi_finite_long": sum(r["long_gc_corrected"] != "NA" for r in bins),
            "cnv_bins": len(cnv),
            "elp_long_finite": sum(r["amplitude"] != "NA" and r["length"] == "150-220"
                                   for r in channels),
            "elp_single_computed": (result / "elpis_single_644_pilot.npz").is_file()}


def extract_one(args, row, expected, env):
    alias = row["sample"]
    run_dir = args.output
    logs = run_dir / "logs"
    errors = logs / f"{alias}.stderr"
    part = run_dir / "coords" / f"{alias}.part"
    coordinates = run_dir / "coords" / alias
    results = run_dir / "results" / alias
    part.mkdir()
    results.mkdir()
    verify_bam(row, args, expected, env, errors)
    run([args.extractor, row["bam"], *(part / (k + ".bin") for k in ("fragments", "mates", "blocks"))],
        env, logs / f"{alias}.coords.tsv", errors)
    run([sys.executable, "-B", SRC / "verify_coords.py", run_dir, alias],
        env, logs / f"{alias}.verify.log", errors)
    part.rename(coordinates)
    for script in ("feature_inputs.py", "cnv_depth_pilot.py", "delfi_canonical_counts.py"):
        options = ["--candidate-panel-depth"] if args.candidate_features and script == "cnv_depth_pilot.py" else []
        run([sys.executable, "-B", SRC / script, args.resources, run_dir, alias, row["panel"], *options],
            env, logs / f"{alias}.{script}.log", errors)
    if args.candidate_features:
        run([sys.executable, "-B", SRC / "fragment_candidate_counts.py", args.resources, run_dir,
             alias, row["panel"], args.offtarget_padding], env, logs / f"{alias}.candidates.log", errors)
    delfi = results / "canonical_delfi"
    run([args.rscript, "--vanilla", SRC / "delfi_100kb_gc_pilot.R", delfi],
        env, logs / f"{alias}.delfi_gc.log", errors)
    run([sys.executable, "-B", SRC / "delfi_telomere_groups.py", delfi],
        env, logs / f"{alias}.delfi_bins.log", errors)
    run([sys.executable, "-B", SRC / "paired_hist.py", run_dir, alias, row["panel"], args.resources],
        env, logs / f"{alias}.pair.log", errors)
    run([sys.executable, "-B", SRC / "paired_harmonics.py", run_dir, alias],
        env, logs / f"{alias}.harmonic.log", errors)
    if args.elpis_engine:
        run([sys.executable, "-B", SRC / "elpis_single_pilot.py",
             args.resources, run_dir, args.elpis_engine, alias, row["panel"]],
            env, logs / f"{alias}.single.log", errors)
    summary = summarize(args, alias)
    with (logs / f"{alias}.coords.tsv").open() as handle:
        summary.update({key: int(value) for key, value in csv.reader(handle, delimiter="\t")
                        if key.startswith(("eligible_", "duplicate_"))})
    for band in ("short", "long"):
        eligible = summary.get(f"eligible_{band}_reads")
        if eligible is not None:
            summary[f"duplicate_{band}_read_fraction"] = summary[f"duplicate_{band}_reads"] / eligible if eligible else None
    if args.candidate_features:
        summary["candidate_geometry"] = args.candidate_geometry[row["panel"]]
    for field in ("tech", "bam_processing", "batch", "flowcell", "lane"):
        if row.get(field):
            summary[field] = row[field]
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "resources", "fasta", "extractor", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--elpis-engine", type=Path)
    parser.add_argument("--elpis-reference", type=Path)
    parser.add_argument("--workers", default=2, type=int)
    parser.add_argument("--candidate-features", action="store_true", help="also write inputs for new feature experiments")
    parser.add_argument("--offtarget-padding", type=int, default=150, help="bait padding for candidate features only")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.offtarget_padding < 0 or (args.offtarget_padding != 150 and not args.candidate_features):
        parser.error("custom off-target padding requires --candidate-features and must be nonnegative")
    for name in ("manifest", "resources", "fasta", "extractor", "output", "elpis_engine", "elpis_reference"):
        value = getattr(args, name)
        if value is not None:
            setattr(args, name, value.resolve(strict=name != "output"))
    if args.elpis_reference and not args.elpis_engine:
        args.elpis_engine = SRC / "elpis_production.py"
    rows = read_manifest(args.manifest)
    expected = verify_reference(args, rows)
    if args.candidate_features:
        args.candidate_geometry = candidate_geometry(args, rows)
    os.umask(0o077)
    args.output.mkdir(parents=True, exist_ok=False)
    for folder in ("coords", "logs", "results", "paired", "tmp"):
        (args.output / folder).mkdir()
    (args.output / "method_ref").symlink_to(args.resources / "method_ref", target_is_directory=True)
    threads = {key: "1" for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}
    env = {**os.environ, **threads, "MRD_FASTA": str(args.fasta), "TMPDIR": str(args.output / "tmp")}
    if args.elpis_reference:
        env["MRD_ELPIS_REFERENCE"] = str(args.elpis_reference)
    outcomes = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending = [pool.submit(extract_one, args, row, expected, env) for row in rows]
        for row, future in zip(rows, pending):
            try:
                outcomes.append({"sample": row["sample"], "panel": row["panel"], "status": "complete",
                                 **future.result()})
            except (ValueError, OSError, subprocess.SubprocessError) as error:
                outcomes.append({"sample": row["sample"], "panel": row["panel"],
                                 "status": "failed", "failure": type(error).__name__})
                print(f'{row["sample"]}: {error}', file=sys.stderr)
    destination = args.output / "run-summary.json"
    destination.write_text(json.dumps(outcomes, indent=2) + "\n")
    good = sum(r["status"] == "complete" for r in outcomes)
    print(f"{good}/{len(outcomes)} samples complete. Summary: {destination}")
    return 0 if good == len(outcomes) else 1


if __name__ == "__main__":
    raise SystemExit(main())

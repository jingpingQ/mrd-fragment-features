#!/usr/bin/env python3
"""Reapply the original long-band CNVkit and ichorCNA frozen normal profiles."""

import argparse
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"


def input_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def reference_wig_keys(path):
    keys = []
    chrom = None
    with path.open() as file:
        for line in file:
            if line.startswith("fixedStep"):
                attrs = dict(token.split("=", 1) for token in line.split()[1:])
                assert tuple(int(attrs[key]) for key in ("start", "step", "span")) == (1, 1_000_000, 1_000_000)
                chrom = attrs["chrom"].removeprefix("chr")
                start = 0
            elif chrom is not None and line.strip() and not line.startswith(("#", "track", "browser")):
                if chrom.isdecimal() and 1 <= int(chrom) <= 22:
                    keys.append((int(chrom), start))
                start += 1_000_000
    if len(keys) != 2897:
        raise ValueError("Frozen ichorCNA WIG should contain 2,897 autosomal bins")
    return keys


def tech_key(row):
    key = row.get("tech", "").split("|")[-1].strip().lower()
    if key not in {"t7", "illumina"}:
        raise ValueError(f"{row['sample']}: require a known T7 or Illumina value in column tech")
    panel = row["panel"]
    if panel not in ("v2", "v3"):
        raise ValueError(f"Unsupported panel {panel}")
    return f"{panel}_{'T7' if key == 't7' else 'Illumina'}_150_220"


def normalize(args, row, keys):
    sample = row["sample"]
    parent = args.run / "results" / sample
    dest = parent / "cnv/primary_150_220"
    dest.mkdir(parents=True, exist_ok=False)
    name = tech_key(row)
    pon = args.resources / "cnv_reference"
    panel_ref = pon / f"{name}_cnvkit_reference.cnn"
    off_ref = pon / f"{name}_pon.rds"
    for path in (panel_ref, off_ref):
        if not path.is_file():
            raise FileNotFoundError(path)
    starts = {(int(r["chrom"]), int(r["start0"])):r for r in input_rows(parent / "cnv_readstart_1mb.tsv")
              if r["region"] == "offtarget"}
    wig = dest / "offtarget.wig"
    with wig.open("w") as output:
        for chrom, position in keys:
            if position == 0:
                output.write(f"fixedStep chrom={chrom} start=1 step=1000000 span=1000000\n")
            row_raw = starts[chrom, position]
            reads = int(row_raw["readstarts_150_220"])
            assert int(row_raw["callable_bases"]) > 0 or reads == 0
            output.write(f"{reads}\n")
    cols = ("chromosome", "start", "end", "gene", "log2", "depth")
    target = dest / "panel.targetcoverage.cnn"
    anti = dest / "empty.antitargetcoverage.cnn"
    with target.open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(cols)
        for r in input_rows(parent / "cnv_aligned_bases_pilot.tsv"):
            if r["region"] != "panel":
                continue
            c, a, b = map(int, (r["chrom"], r["start0"], r["end0"]))
            width = int(r["callable_bases"])
            assert width == b - a and width > 0
            value = int(r["aligned_bases_150_220"]) / width
            writer.writerow((c, a, b, f"bait_{c}_{a}_{b}", math.log2(value) if value else -20, value))
    with anti.open("w", newline="") as output:
        csv.writer(output, delimiter="\t").writerow(cols)
    env = {**os.environ, "PATH": str(args.runtime / "bin") + os.pathsep + os.environ["PATH"],
           "CONDA_PREFIX": str(args.runtime)}
    env.pop("LD_LIBRARY_PATH", None)
    with (dest / "normalization.log").open("w") as log:
        subprocess.run([args.runtime / "bin/cnvkit.py", "fix", target, anti, panel_ref,
                        "-o", dest / "panel.cnr"], check=True, env=env, stdout=log, stderr=log)
        subprocess.run([args.runtime / "bin/Rscript", "--vanilla", SRC / "cnv_frozen_offtarget.R",
                        args.resources / "method_ref", wig, off_ref, dest / "offtarget.tsv"],
                       check=True, env=env, stdout=log, stderr=log)
    print(f"{sample}: long CNV complete", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("run", "resources", "runtime", "manifest"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--candidates", action="store_true", help="compare short, long and pooled candidate CNV")
    parser.add_argument("--build-reference", action="store_true", help="fit candidate references on training normals")
    parser.add_argument("--reference-dir", type=Path, help="candidate reference directory")
    parser.add_argument("--min-normals", type=int, default=10, help="minimum training normals for a candidate reference")
    parser.add_argument("--min-callable-fraction", type=float, default=.5, help="minimum callable bin fraction when fitting")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.candidates != bool(args.reference_dir) or (args.build_reference and not args.candidates):
        parser.error("--candidates requires --reference-dir, and --build-reference is for candidates only")
    if args.min_normals < 2 or not 0 < args.min_callable_fraction <= 1:
        parser.error("require at least two training normals and a callable fraction in (0, 1]")
    keys = reference_wig_keys(args.resources / "method_ref/gc_hg19_1000kb.wig")
    if args.candidates:
        sys.path.insert(0, str(SRC))
        from cnv_candidates import run_candidates

        run_candidates(args, keys)
        return
    rows = input_rows(args.manifest)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for job in [pool.submit(normalize, args, row, keys) for row in rows]:
            job.result()


if __name__ == "__main__":
    main()

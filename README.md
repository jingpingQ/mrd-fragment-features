# MRD fragment features

Extract hg19 fragmentomics features from coordinate-sorted paired-end BAMs. This runner ports the cluster extractor and feature geometry to Linux without LSF. BAMs are opened read-only and supply coordinates and aligned blocks. The sequence-dependent stages read the configured hs37d5 FASTA.

The primary bins are 100–149 bp and 150–220 bp. Panel attribution uses the version-specific raw bait BED, and off-target fragments stay outside bait intervals padded by 150 bp. Reference gaps and masking intervals are applied to both regions.

## Setup

Use Python 3.10+ with NumPy, samtools, a C++17 compiler, HTSlib with pkg-config metadata, and base R. Add the runtime's pkg-config and dynamic-library directories if HTSlib is installed in an isolated environment.

    ./scripts/build-extractor.sh

Supply the following reference files in a private directory outside the checkout.

- references/hs37d5.fa.fai, the frozen coordinate index
- references/MRDULTRA_v2.1.0.panel.raw.bed and/or references/MRDULTRA_v3.0.0.panel.raw.bed
- references/filters.hg19.bed and references/gaps.hg19.bed
- method_ref/delfi_genome_windows.tsv
- paired/mgw.b64, the frozen pentamer lookup table
- A local hs37d5 FASTA with its own .fai index

The sample manifest is a tab-separated file with columns `sample`, `panel`, and `bam`. Use a private alias such as `M000001`, the verified `v2` or `v3` panel version, and the absolute BAM path. Use the sequencing manifest to assign the panel version.

    python run_features.py --manifest /private/place/samples.tsv \
      --resources /private/place/resources --fasta /reference/hs37d5.fa \
      --extractor ./build/fragment_coords --output /private/place/pilot-01 --workers 2

For the frozen ELPIS single-end block, prepare the packed reference using the private lookup, reference manifest, patch, and checksums.

    python scripts/build-packed-reference.py --fasta /reference/hs37d5.fa \
      --patch-directory /private/place/elpis-patch --output /private/place/elpis-packed

Then pass `--elpis-reference /private/place/elpis-packed` to the runner. The single-end engine is included and uses the verified packed reference. The paired-end histogram and harmonics run independently. The run summary identifies samples with a computed single-end block.

## Outputs and model compatibility

- Coordinate sidecars, read and fragment counts, and four-cell QC.
- Canonical 100 kb DELFI counts, per-sample GC correction, and 504 aggregated windows per region. The primary length split is labelled MRD.
- On-target aligned-base counts and off-target 1 Mb read-start and aligned-base counts. Optional native CNV normalization requires the frozen matched normals or reference profiles and the matching CNVkit/ichorCNA environments. The archived pilot scripts show the normal-reference construction.
- ELPIS paired-end histograms and 36 harmonic channels per region and length. Use the long-band harmonics for the primary model.
- ELPIS single-end values when the compatible engine is supplied.
- A run summary and per-sample logs. Start each run in a new output directory.

This repository contains extraction source. The historical benchmark's feature assembly, fitted model checkpoints, training-normal assets, and validation metadata are deployment inputs. Keep patient data and institution-specific reference assets outside Git.

For the long-band normalized CNV features, use a separate environment with CNVkit 0.9.12 and ichorCNA 0.3.2. Supply the frozen profiles in `cnv_reference/` and the ichorCNA GC, mappability, and centromere tables in `method_ref/`. The manifest must also have a `tech` column with the exact training-reference technology, T7 or Illumina.

    python scripts/normalize-long-cnv.py --run /private/place/pilot-01 \
      --manifest /private/place/samples.tsv --runtime /private/place/cnv-runtime \
      --resources /private/place/resources

Assemble the frozen 4,140 columns by supplying the original column-order file. Unavailable columns remain NaN and are counted by family in the coverage report.

    python scripts/assemble-features.py --run /private/place/pilot-01 \
      --schema /private/place/benchmark-column-order.json --output /private/place/pilot-features.npz

The frozen new-feature branch can be replayed with an exported numeric model
archive. It applies the fitted imputation, scaling, clipping, PCA and logistic
regression. The output is a branch score. The combined model has its own
inputs and decision rule.

    python scripts/score-frozen-branch.py --features /private/place/pilot-features.npz \
      --model /private/place/new-only-frozen.npz --output /private/place/pilot-scores.tsv

For runs that require a feature block, pass `--min-family-coverage FAMILY FRACTION` to the scorer. For example, `--min-family-coverage cnv 0.5` checks that at least half of the active CNV columns are observed in each sample before imputation. Select coverage thresholds from training and validation data. The flag can be repeated for different families.

## Candidate length and CNV features

Pass `--candidate-features` to `run_features.py` for training normals and evaluation samples. Include the verified `tech` in each manifest. Use consistent sample aliases across runs and reserve distinct patients for fitting and evaluation. Candidate files live under each sample's `candidates/` directory and use a separate feature definition from the frozen 4,140 columns.

`bait_distance_qc.tsv` counts fragment midpoints and callable bases in successive bands around the nearest bait, before padding is applied. Compare short- and long-band counts per callable base in healthy samples. Rerun candidate extraction with `--offtarget-padding` if the distance profiles support changing the default of 150 bp. The runner records padding and the input BED and window hashes for reference matching. The rebuilt extractor supplies eligible and duplicate-flagged alignment counts and fractions by length. Optional manifest fields `bam_processing`, `batch`, `flowcell`, and `lane` carry verified upstream metadata into the run summary for QC.

### Fragment length proportions

Each panel fragment is assigned to the bait it overlaps most. Each off-target fragment is counted by its midpoint in an eligible 100 kb window. Fit the reference on training normals for each panel and technology, then apply it to a disjoint evaluation manifest.

    python scripts/fragment-ratio.py --run /private/place/normal-run \
      --manifest /private/place/training-normals.tsv --fit --reference /private/place/ratio-reference.json
    python scripts/fragment-ratio.py --run /private/place/evaluation-run \
      --manifest /private/place/evaluation.tsv --reference /private/place/ratio-reference.json \
      --gc-fasta /reference/hs37d5.fa --resources /private/place/resources \
      --output /private/place/length-qc.tsv --matrix /private/place/length-features.tsv

The long TSV reports a shrunken short fraction and its log short-to-long ratio residual against the matched normal expectation. It aggregates by chromosome on target and by DELFI window group off target, with an overall row per region. Empty off-target windows retain their callable bases in density calculations. Keep `short_per_mb`, `long_per_mb`, and the coverage fields in the long TSV for QC.

The wide `--matrix` TSV exports the global residual and the regional deviation from that residual. With `--gc-fasta` and `--resources`, it also exports GC-adjusted regional deviations. The fit uses callable reference GC and a depth-weighted local linear curve per sample and region, before aggregation. The adjustment preserves the pooled expected short fraction. It emits `NA` for adjusted values when the sample has insufficient GC support. Compare the raw and adjusted regional columns in matched held-out controls. Existing candidate counts can be reused for GC adjustment with their original resources.

Use `--write-matrix-schema` when exporting the model-training matrix and `--matrix-schema` with that file when exporting held-out samples. Use the same GC and CNV options for both runs. Held-out rows follow the saved column order and use `NA` for unavailable features.

New candidate references default to `--min-normals 10` in both the ratio and CNV commands. Ratio and off-target CNV references also require this support at each retained locus. For a smaller pilot, set `--min-normals` explicitly.

### CNV by length band

Candidate panel depth counts the union of the two mates' alignment blocks. Candidate off-target read starts are scaled by callable bases before ichorCNA correction. Each band uses a separate normal reference for its panel and technology. The comparison covers 100–149 bp, 150–220 bp, and pooled 100–220 bp, the full interval in the coordinate sidecars. Supply the reference FASTA as `method_ref/hs37d5.fa` with its `.fai` for CNVkit reference fitting.

    python scripts/normalize-long-cnv.py --candidates --build-reference \
      --run /private/place/normal-run --manifest /private/place/training-normals.tsv \
      --runtime /private/place/cnv-runtime --resources /private/place/resources \
      --reference-dir /private/place/cnv-candidate-reference
    python scripts/normalize-long-cnv.py --candidates \
      --run /private/place/evaluation-run --manifest /private/place/evaluation.tsv \
      --runtime /private/place/cnv-runtime --resources /private/place/resources \
      --reference-dir /private/place/cnv-candidate-reference

Each sample's `candidates/cnv/features.tsv` contains chromosome summaries and off-target 5 Mb medians with bin support. Add `--include-cnv` to the matrix export to include the normalized candidate CNV columns. Zero-depth panel bins are excluded from sample summaries. Panel means and standard deviations use CNVkit weights. The off-target output omits empty bins and bins below the callable fraction set during reference fitting. In cross-validation, fit references and select settings using the training patients of each fold.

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

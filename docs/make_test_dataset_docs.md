# make_test_dataset.py – CNV Benchmark Dataset Generator

## Overview

`make_test_dataset.py` generates a full benchmark dataset of synthetic samples with
known Copy Number Variations (CNVs).  It uses `CnvGenerator` from `gen_cnvs.py` to
produce CNV BED files, mutated reference FASTA files, simulated paired-end reads,
and sorted BAM files for every sample.  Optionally, variable-depth WGS (vdWGS) BAMs
can be derived where off-target (background) regions are downsampled to a lower
coverage while target regions are kept at full depth.

The dataset is organised into **one directory per CNV length class** (e.g. `500kb/`,
`100kb/`, `60kb/`) so that CNV callers can be benchmarked separately for each length.
Inside each class directory, *N* replicate samples are generated — each sample
contains only CNVs of that single length, with positions independently randomised.

All common parameters (reference FASTA, chromosomes, region filters, CNV
composition, RNG seed) are read from an INI configuration file via `configparser`.
The script imports `CnvGenerator` directly and drives it programmatically; it does
**not** shell out to `gen_cnvs.py`.

## Features

- **Config‑driven**: All static parameters live in a single INI file.
- **Per‑length‑class isolation**: Separate directories for each CNV size let you
  benchmark caller sensitivity as a function of event size.
- **Replicates**: Multiple samples per class — same CNV count and length, different
  positions — enable statistical evaluation.
- **Full pipeline**: For each sample: CNV positions → mutated reference → ART
  reads → BWA alignment → sorted BAM.
- **Variable‑depth WGS (optional)**: Produces a second BAM where target regions
  (specified by a BED file) remain at full depth while the rest of the genome is
  downsampled.  Mirrors the logic of `test_data/500kb/vd.sh`.
- **Reproducibility**: Per-sample seeds are derived deterministically from the
  config base seed, length class, and sample index.

## Dependencies

### Python libraries

| Library | Purpose |
|---------|---------|
| `numpy` | variants matrix construction |
| `pysam` | (transitive via `CnvGenerator`) |
| `configparser` | INI file parsing |

### External tools (must be in `PATH`)

| Tool | Used by | Purpose |
|------|---------|---------|
| `art_illumina` | `CnvGenerator` | Read simulation |
| `bwa` | `CnvGenerator` | Read alignment |
| `samtools` | `CnvGenerator` / `_generate_vardepth_bam` | BAM processing, sorting, indexing, splitting, downsampling |

## Configuration file

The INI file is parsed with `configparser` and has the following sections:

### `[reference]`

| Key | Type | Description |
|-----|------|-------------|
| `fasta` | path | Path to reference FASTA (must be indexed with `samtools faidx`). |

### `[chromosomes]`

| Key | Type | Description |
|-----|------|-------------|
| `list` | comma‑separated str | Chromosome names to use.  Leave empty to use all chromosomes from the FASTA index. |

### `[chromosome_probabilities]`

| Key | Type | Description |
|-----|------|-------------|
| `pvals` | comma‑separated float | Per‑chromosome probabilities for CNV placement (must sum to 1).  Leave empty for uniform‑by‑length. |

### `[regions]`

| Key | Type | Description |
|-----|------|-------------|
| `whitelist_bed` | path | BED file of regions where CNVs **can** be placed.  Leave empty to disable. |
| `blacklist_bed` | path | BED file of regions to **exclude** from CNV placement.  Leave empty to disable. |

### `[vdwgs]`

| Key | Type | Description |
|-----|------|-------------|
| `target_regions` | path | BED file of target regions kept at full depth in vdWGS BAMs.  **Mandatory** when `--vdwgs` is passed. |

### `[cnv]`

| Key | Type | Description |
|-----|------|-------------|
| `lengths` | comma‑separated int | CNV length classes in **kilobases** (e.g. `500,100,60`).  Each defines a separate output directory. |
| `numbers` | comma‑separated int | How many CNVs of the corresponding length to insert into each sample.  A single integer is repeated for all lengths.  Must match `lengths` in length. |
| `num_samples` | int | Number of replicate samples to create inside each length directory. |
| `types` | comma‑separated int | Allowed copy‑number states (e.g. `0,1,3,4,5`).  Default if empty: `(0,1,3,4,5)` (set by `CnvGenerator`). |
| `dist` | comma‑separated float | Probability distribution over `types` (must sum to 1).  Leave empty for uniform. |

### `[rng]`

| Key | Type | Description |
|-----|------|-------------|
| `seed` | int | Base random seed.  Per‑sample seeds are computed as `seed + length_bp + sample_idx`. |

## Command‑line interface

```
usage: make_test_dataset.py [-h] -c CONFIG -o OUT_DIR
                            [--target-read-depth TARGET_READ_DEPTH]
                            [--vdwgs] [--offtarg-read-depth OFFTARG_READ_DEPTH]
```

### Required arguments

| Argument | Description |
|----------|-------------|
| `-c`, `--config` | Path to the INI configuration file. |
| `-o`, `--out-dir` | Output root directory.  Must not already exist. |

### Optional arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--target-read-depth` | `10.0` | Total sequencing depth for the WGS BAMs. |
| `--vdwgs` | *off* | Enable variable‑depth WGS BAM generation.  Requires `target_regions` in `[vdwgs]`. |
| `--offtarg-read-depth` | `1.0` | Read depth for off‑target (background) regions in vdWGS BAMs.  Must satisfy `0 < value < target-read-depth`. |

## Output structure

```
out_dir/
├── config.ini                   # effective configuration dump
├── 500kb/                       # length class from lengths[0]
│   ├── 1/                       # sample #1
│   │   ├── sample.bed           # CNV positions (0‑based BED, 4 cols)
│   │   ├── sample0.fa           # mutated reference — haplotype 0
│   │   ├── sample1.fa           # mutated reference — haplotype 1
│   │   ├── sample.sorted.bam    # WGS aligned BAM
│   │   ├── sample.sorted.bam.bai
│   │   ├── sample_vardepth.bam  # vdWGS BAM (only with --vdwgs)
│   │   └── sample_vardepth.bam.bai
│   ├── 2/
│   │   └── ...                  # same CNV count, different positions
│   └── ...                      # up to num_samples
├── 100kb/                       # length class from lengths[1]
│   └── 1/ … N/
└── 60kb/                        # length class from lengths[2]
    └── 1/ … N/
```

Key points:
- Every sample **inside a given length class** has the same number of CNVs, all
  exactly that length.  No 100 kb CNVs appear in the `500kb/` directory.
- CNV positions are randomised independently for each sample.
- The `config.ini` dump at the root captures the full effective configuration,
  making each dataset self‑documenting and reproducible.

## Usage examples

### 1. Simple WGS‑only dataset

```bash
python make_test_dataset.py \
  -c test_dataset_config.ini \
  -o wgs_dataset \
  --target-read-depth 10
```

Produces `wgs_dataset/` with one directory per length class defined in the config,
each containing `num_samples` samples with full‑depth WGS BAMs.

### 2. Dataset with variable‑depth WGS

```bash
python make_test_dataset.py \
  -c test_dataset_config.ini \
  -o vdwgs_dataset \
  --target-read-depth 10 \
  --vdwgs \
  --offtarg-read-depth 1
```

Produces the same WGS BAMs as above, plus a `sample_vardepth.bam` per sample where
target regions are at 10× and background is downsampled to ~1×.  The
`[vdwgs] target_regions` BED must be set in the config.

### 3. Minimal config for a single length class

```ini
[reference]
fasta = /path/to/hg38.fa

[cnv]
lengths = 500
numbers = 5
num_samples = 20
```

```bash
python make_test_dataset.py -c minimal.ini -o quick_test
```

Creates `quick_test/500kb/` with 20 samples, each containing 5 non‑overlapping
500 kb CNVs.  All other sections are left empty and fall back to defaults.

### 4. Verifying the output

```bash
python verify_test_dataset.py \
  -d vdwgs_dataset \
  -t target_regions.bed \
  --max-samples 2
```

Checks (A) directory structure and file presence, (B) CNV coverage deviation from
expected copy‑number ratios, and (C) vdWGS target vs. background coverage levels.

## How it works

### Pipeline per sample

1. **`CnvGenerator` instantiation** — created with the `variants_matrix` for the
   current length class (e.g. `[[500000, 5]]` — 5 CNVs of 500 kb).
2. **`generate_cnvs()`** — places non‑overlapping CNVs in accessible regions,
   respecting whitelist/blacklist and chromosome probabilities.
3. **`dump_cnv_file()`** — writes the CNV BED.
4. **`generate_mutated_reference()`** — produces two haploid FASTA files with
   haplotype‑specific CNV application.
5. **`generate_reads()`** — runs `art_illumina` on each haplotype at half the
   requested depth, merges FASTQ files with `_hap0`/`_hap1` suffixes.
6. **`generate_and_process_bam()`** — aligns with `bwa mem`, sorts and indexes
   with `samtools`.
7. **`cleanup()`** — removes intermediate ART FASTQ, SAM, and unsorted BAM files.

### vdWGS derivation

When `--vdwgs` is enabled, an additional step runs after the WGS BAM is ready:

1. **Split**: `samtools view -b -L <target_regions.bed> -U background_full.bam <wgs.bam> -o roi_full.bam`
2. **Downsample background**: `samtools view -b -s <seed.fraction> background_full.bam -o background_downsampled.bam`
3. **Merge**: `samtools merge -c -f <vardepth.bam> roi_full.bam background_downsampled.bam`
4. **Index**: `samtools index <vardepth.bam>`
5. **Cleanup**: remove `roi_full.bam`, `background_full.bam`, `background_downsampled.bam`

The downsample fraction is `offtarg_depth / target_depth` (e.g. 1/10 = 0.1).

### Seed derivation

Each sample gets a deterministic seed:

```
sample_seed = config_seed + length_bp + sample_idx
```

This ensures that runs are reproducible, and that samples within the same length
class have independent CNV positions.

## Verification

Use `verify_test_dataset.py` to validate a generated dataset:

```bash
python verify_test_dataset.py -d <dataset_root> -t <target_regions.bed>
```

It checks:
- **Structure**: all expected directories and files exist and are non‑empty.
- **CNV coverage**: `samtools depth -b <cnv.bed>` confirms the observed
  coverage ratio matches the expected copy‑number ratio (e.g. CN=1 → ~0.5×,
  CN=4 → ~2.0× relative to background).
- **vdWGS coverage**: target regions are at `--target-read-depth`, background
  is at `--offtarg-read-depth`.

## See also

- [`gen_cnvs_docs.md`](gen_cnvs_docs.md) — documentation for the underlying
  `CnvGenerator` class.
- `vd.sh` — the original shell script on which the vdWGS
  derivation logic is based.
- `verify_test_dataset.py` — dataset verification script.

# gen_cnvs.py – CNV Simulation Pipeline

## Overview

`gen_cnvs.py` is a Python script that simulates Copy Number Variations (CNVs) in a reference genome, generating synthetic sequencing data with known CNV positions. It creates mutated reference FASTA files, simulates paired‑end reads with ART, aligns them with BWA, and outputs a sorted BAM file along with a BED file of the simulated CNVs. The tool is designed for benchmarking CNV‑calling pipelines and generating training data for machine‑learning approaches.

## Features

- **CNV generation**: Simulates CNVs of user‑specified lengths and copy‑number states (0,1,3,4,5 by default).
- **Region filtering**: Supports whitelist and blacklist BED files to restrict CNV placement to specific genomic regions.
- **Multi‑chromosome support**: Distributes CNVs across chromosomes according to supplied probabilities or uniformly by chromosome length.
- **Haplotype‑aware simulation**: Generates two haploid reference sequences (haplotype0 and haplotype1) with independent CNV states.
- **Read simulation**: Uses ART Illumina to produce synthetic paired‑end reads with realistic error profiles.
- **Alignment pipeline**: Aligns reads with BWA, sorts and indexes the resulting BAM file.
- **Clean‑up**: Automatically removes intermediate files, keeping only the final mutated references, BAM, index and CNV BED.

## Dependencies

The script requires the following external tools and Python libraries:

### Python libraries
- `pysam` – for FASTA and BAM handling
- `numpy` – for random number generation and array operations

### External tools (must be in `PATH`)
- `art_illumina` – read simulator (part of ART)
- `bwa` – read aligner
- `samtools` – BAM sorting and indexing

## Class `CnvGenerator`

### Constructor

```python
CnvGenerator(
    ref_fasta_path: str,
    variants_matrix: list[tuple[int]],  # [(LEN_IN_BP, COUNT), ...]
    chrom: None|list[str] = None,
    blacklist_bed: None|str = None,
    whitelist_bed: None|str = None,
    *,
    pvals: None|list[int] = None,
    rng_state: None|int = None,
    cn_dist: None|list[int] = None,
    cn_types: None|list[int] = None,
    no_cnv: bool
)
```

**Parameters**

| Parameter | Type | Description |
|-----------|------|-------------|
| `ref_fasta_path` | str | Path to reference FASTA file (must be indexed with `samtools faidx`). |
| `variants_matrix` | list[tuple] | List of `(length_bp, count)` pairs specifying how many CNVs of each length to generate. |
| `chrom` | list[str] or None | List of chromosome names to use; defaults to all references in the FASTA. |
| `blacklist_bed` | str or None | BED file of regions where CNVs **cannot** be placed. |
| `whitelist_bed` | str or None | BED file of regions where CNVs **can** be placed (intersection with accessible regions). |
| `pvals` | list[int] or None | Probability for each chromosome (must sum to 1). If `None`, probabilities are proportional to chromosome lengths. |
| `rng_state` | int or None | Seed for reproducible random number generation. |
| `cn_dist` | list[int] or None | Probability distribution over `cn_types`. If `None`, uniform distribution is used. |
| `cn_types` | list[int] or None | List of allowed copy‑number states (e.g., `[0,1,3,4,5]`). Default is `(0,1,3,4,5)`. |
| `no_cnv` | bool | If `True`, skip CNV generation entirely (useful for generating a "normal" control dataset). |

### Key Methods

#### `generate_cnvs()`
Generates non‑overlapping CNVs across the specified chromosomes, respecting whitelist/blacklist constraints and accessible (non‑`N`) regions. Results are stored in `self.variants` dictionary (chromosome → list of `(chrom, start, end, cn_type)` tuples).

#### `dump_cnv_file(path: str)`
Writes the generated CNVs to a BED file. Coordinates are **0‑based, half‑open** (standard BED format).

#### `generate_mutated_reference(output0: str, output1: str)`
Creates two mutated reference FASTA files:
- `output0`: haplotype0 (CNVs with odd copy‑number states removed)
- `output1`: haplotype1 (CNVs with even copy‑number states removed)

If `no_cnv` is `True`, both outputs are simply copies of the original reference.

#### `generate_reads(output: str, read_depth: float)`
Runs ART Illumina separately on the two haploid references, each with half of the requested depth. Merges the resulting FASTQ files while adding haplotype‑specific suffixes (`_hap0`, `_hap1`) to read names.

#### `generate_and_process_bam(output: str)`
Calls BWA to align the merged reads, then uses `samtools view`, `sort`, and `index` to produce a sorted, indexed BAM file.

#### `cleanup()`
Deletes intermediate files (ART‑generated FASTQ, SAM, unsorted BAM) while preserving the final mutated references, sorted BAM, index, and CNV BED.

## Command‑line Interface

```
usage: gen_cnvs.py [-h] -f FASTA [-n NUMBER] [-l LENGTH] [-o OUTPUT] [--chrom CHROM]
                   [--whitelist-bed WHITELIST_BED] [--blacklist-bed BLACKLIST_BED]
                   [-m] [--no-cnv] [--cn-dist CN_DIST] [--cn-types CN_TYPES]
                   [--chrom-pvals CHROM_PVALS] [--read-depth READ_DEPTH]
```

### Required arguments

| Argument | Description |
|----------|-------------|
| `-f`, `--fasta` | Path to reference FASTA (must be indexed with `samtools faidx`). |

### CNV specification

| Argument | Description |
|----------|-------------|
| `-n`, `--number` | Comma‑separated list of CNV counts per length (e.g., `"100,50,10"`). Default `"10"`. |
| `-l`, `--length` | Comma‑separated list of CNV lengths in **kilobases** (e.g., `"100,200,300"`). Default `"100"`. |
| `--no-cnv` | Skip CNV generation (produce a normal sample). |

### Region filtering

| Argument | Description |
|----------|-------------|
| `--chrom` | Comma‑separated list of chromosome names; defaults to all chromosomes in the FASTA. |
| `--whitelist-bed` | BED file of regions **allowed** for CNV placement. |
| `--blacklist-bed` | BED file of regions **excluded** from CNV placement. |

### Advanced options

| Argument | Description |
|----------|-------------|
| `--cn-types` | Comma‑separated list of copy‑number states (e.g., `"0,1,3,4,5"`). |
| `--cn-dist` | Comma‑separated probability distribution over `cn_types` (must sum to 1). |
| `--chrom-pvals` | Comma‑separated probabilities for each chromosome (must sum to 1). |
| `--read-depth` | Total sequencing depth (default 10×). |
| `-m`, `--mutate-ref` | Generate mutated references, simulate reads, align and produce a BAM. |

### Output

| Argument | Description |
|----------|-------------|
| `-o`, `--output` | Output prefix (default `"cnv_variants"`). |

All generated files will use this prefix:
- `<prefix>.bed` – CNV locations in BED format.
- `<prefix>0.fa`, `<prefix>1.fa` – mutated reference FASTA files (if `-m`).
- `<prefix>.sorted.bam`, `<prefix>.sorted.bam.bai` – aligned, sorted BAM and index (if `-m`).

## Input/Output Formats

### Input FASTA

A standard FASTA file of the reference genome. Must be indexed with `samtools faidx` (required by `pysam.FastaFile`).

### BED files (whitelist/blacklist)

Standard 0‑based, half‑open BED format (three columns: `chrom`, `start`, `end`). Additional columns are ignored.

### Output BED file

The CNV list is written as a four‑column BED file:

```
chrom<tab>start<tab>end<tab>copy_number
```

Coordinates are **0‑based, half‑open**.

### Mutated reference FASTA

Two FASTA files are produced:
- `<prefix>0.fa`: haplotype0 (odd copy‑number states removed)
- `<prefix>1.fa`: haplotype1 (even copy‑number states removed)

Each file contains all chromosomes; chromosomes without CNVs are copied unchanged.

### Simulated reads

ART generates paired‑end reads (150 bp, 350 bp insert size, HiSeq 2500 error profile). The script merges the two haplotypes into a single pair of FASTQ files (`<prefix>1.fq`, `<prefix>2.fq`) with read names suffixed by `_hap0` or `_hap1` before the `/1` or `/2` pairing indicator.

### BAM file

Reads are aligned with BWA‑MEM, sorted by coordinate, and indexed with samtools. The resulting `<prefix>.sorted.bam` is ready for downstream analysis.

## Usage Examples

### 1. Generate only CNV locations

```bash
python gen_cnvs.py -f hg38.fa -n 100,50,10 -l 100,200,300 -o my_cnvs
```

Produces `my_cnvs.bed` with 100 CNVs of 100 kb, 50 of 200 kb, and 10 of 300 kb, distributed across all chromosomes proportionally to their lengths.

### 2. Restrict to specific chromosomes with whitelist/blacklist

```bash
python gen_cnvs.py -f hg38.fa -n 20 -l 50 --chrom chr1,chr2,chr3 \
  --whitelist-bed coding_regions.bed --blacklist-bed gaps.bed -o test
```

Generates 20 CNVs of 50 kb on chromosomes 1‑3, only inside `coding_regions.bed` and outside `gaps.bed`.

### 3. Full pipeline with read simulation and alignment

```bash
python gen_cnvs.py -f hg38.fa -n 50 -l 100 -m --read-depth 30 -o full_sim
```

Creates `full_sim.bed`, `full_sim0.fa`, `full_sim1.fa`, `full_sim.sorted.bam` (and `.bai`) with 30× coverage.

### 4. Normal sample (no CNVs)

```bash
python gen_cnvs.py -f hg38.fa --no-cnv -m --read-depth 20 -o normal_sample
```

Simulates a diploid sample without any CNVs, producing a BAM file for control experiments.

## Implementation Details

### CNV placement algorithm

1. **Find accessible regions**: Scan each chromosome for contiguous stretches of non‑`N` bases.
2. **Apply whitelist/blacklist**: Intersect with whitelist, subtract blacklist regions.
3. **Filter by size**: Keep only regions long enough to accommodate the smallest requested CNV length.
4. **Multinomial distribution**: Distribute the total number of CNVs of each length across chromosomes according to `chrom_pvals`.
5. **Random placement**: For each chromosome, pick a random position within the usable space, split the free‑list region, and record the CNV.

### Haplotype‑specific CNV application

Copy‑number states are interpreted as total copy number in a diploid genome. The script assumes that odd copy numbers result from a CNV on one haplotype and a normal copy on the other. For a CNV with state `cn`:
- If `cn` is even, both haplotypes receive `cn/2` copies of the region.
- If `cn` is odd, haplotype0 receives `(cn+1)/2` copies, haplotype1 receives `(cn-1)/2` copies (or vice‑versa, depending on the `skip_odd` flag).

### Random number generation

The script uses `numpy.random.default_rng` with a seed derived from the `rng_state` parameter, ensuring reproducibility.

## Troubleshooting

- **FASTA index missing**: Run `samtools faidx <reference.fasta>` before using the script.
- **ART not found**: Install ART Illumina and ensure `art_illumina` is in `PATH`.
- **BWA/samtools not found**: Install these tools (e.g., via conda: `conda install bwa samtools`).
- **Memory issues**: For large genomes, ensure sufficient RAM for ART and BWA.

## License and Citation

This script is part of the itmo‑genotek‑cnv project. Please refer to the project repository for license information and citation guidelines.

# CNV Calling Benchmark — Test Dataset Pipeline

**Dataset**: `test_chi` (synthetic, 1 Mb/chromosome × 25 chromosomes, hg19‑derived)  
**Caller**: CNVkit 0.9.12 (pooled‑reference mode, CBS segmentation)  
**Date**: 2026-06-16

---

## 1. Test Dataset

| Parameter | Value |
|-----------|-------|
| Reference | `hg19_1M.fa` (25 chromosomes × 1 Mb) |
| CNV classes | 500 kb, 100 kb, 60 kb |
| Samples per class | 4 |
| WGS depth | 10× genome‑wide |
| vdWGS depth | 10× in target regions, 1× background |
| CNV types | Random from {0, 1, 3, 4, 5} |

Each sample contains exactly **one CNV** of the class‑specific length, placed at a
random non‑overlapping position.

---

## 2. Pipeline

Both WGS and vdWGS BAMs are processed with **CNVkit in pooled‑reference mode**:

1. **Reference building** — all 4 samples in a class are pooled to build a CNVkit
   reference (`.cnn`).  No hold‑out normals; every sample is both reference
   contributor and test sample (`cnvkit.py reference`).
2. **Coverage** — per‑sample target‑coverage is computed from the shared bin
   definitions (`cnvkit.py coverage`).
3. **Normalisation** — GC and mappability bias correction, log‑ratio calculation
   (`cnvkit.py fix`).
4. **Segmentation** — CBS (circular binary segmentation).
5. **Calling** — discrete copy numbers, filtered to bins with non‑neutral `cn`
   (`cnvkit.py call --filter cn`).
6. **Export** — DEL / DUP BED from `call.cns` (CN < 2 → DEL, CN > 2 → DUP).

### WGS mode

- **Binning**: `cnvkit.py autobin -m wgs` → ~20 kb bins (1 200 bins genome‑wide).
- **Threshold**: `1e-5`.

### vdWGS mode

- **Binning**: same WGS‑style autobin on the vdWGS BAM (whole‑genome, uniform
  bins).  This captures both on‑target (10×) and off‑target (1×) signal.
- **Threshold**: `0.001` (more permissive for low‑coverage off‑target regions).
- **No `--drop-outliers`** — aggressive outlier removal masks genuine CNV signal
  in the sparse off‑target background.

### Evaluation

Each predicted BED is matched against the ground‑truth BED using greedy one‑to‑one
reciprocal‑overlap matching (threshold 50 %).  Metrics are computed per sample,
then aggregated per class and mode.

---

## 3. Results

### 3.1 Per‑Class Summary

| Class | Mode | Samples | TP | FP | FN | Precision | Recall | F1 |
|-------|------|---------|----|----|----|-----------|--------|-----|
| 100kb | WGS  | 4 | 4 | 1 | 0 | 80.0% | 100.0% | 0.889 |
| 500kb | WGS  | 4 | 4 | 1 | 0 | 80.0% | 100.0% | 0.889 |
| 60kb  | WGS  | 4 | 4 | 1 | 0 | 80.0% | 100.0% | 0.889 |
| 100kb | vdWGS| 4 | 4 | 3 | 0 | 57.1% | 100.0% | 0.727 |
| 500kb | vdWGS| 4 | 4 | 2 | 0 | 66.7% | 100.0% | 0.800 |
| 60kb  | vdWGS| 4 | 0 | 0 | 4 | — | 0.0% | 0.000 |

### 3.2 Per‑Sample Detail

| Class | Mode | Sample | TP | FP | FN | Precision | Recall | F1 |
|-------|------|--------|----|----|----|-----------|--------|-----|
| 100kb | WGS  | 1 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 100kb | WGS  | 2 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 100kb | WGS  | 3 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 100kb | WGS  | 4 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 500kb | WGS  | 1 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 500kb | WGS  | 2 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 500kb | WGS  | 3 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 500kb | WGS  | 4 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 60kb  | WGS  | 1 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 60kb  | WGS  | 2 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 60kb  | WGS  | 3 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 60kb  | WGS  | 4 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 100kb | vdWGS| 1 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 100kb | vdWGS| 2 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 100kb | vdWGS| 3 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 100kb | vdWGS| 4 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 500kb | vdWGS| 1 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 500kb | vdWGS| 2 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 500kb | vdWGS| 3 | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| 500kb | vdWGS| 4 | 1 | 1 | 0 | 50.0% | 100.0% | 0.667 |
| 60kb  | vdWGS| 1 | 0 | 0 | 1 | — | 0.0% | 0.000 |
| 60kb  | vdWGS| 2 | 0 | 0 | 1 | — | 0.0% | 0.000 |
| 60kb  | vdWGS| 3 | 0 | 0 | 1 | — | 0.0% | 0.000 |
| 60kb  | vdWGS| 4 | 0 | 0 | 1 | — | 0.0% | 0.000 |

### 3.3 DEL / DUP Breakdown

#### 100kb — WGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 2 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| DUP | 2 | 1 | 0 | 66.7% | 100.0% | 0.800 |

#### 500kb — WGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| DUP | 3 | 1 | 0 | 75.0% | 100.0% | 0.857 |

#### 60kb — WGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 2 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| DUP | 2 | 1 | 0 | 66.7% | 100.0% | 0.800 |

#### 100kb — vdWGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 2 | 1 | 0 | 66.7% | 100.0% | 0.800 |
| DUP | 2 | 2 | 0 | 50.0% | 100.0% | 0.667 |

#### 500kb — vdWGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 1 | 0 | 0 | 100.0% | 100.0% | 1.000 |
| DUP | 3 | 2 | 0 | 60.0% | 100.0% | 0.750 |

#### 60kb — vdWGS

| Type | TP | FP | FN | Precision | Recall | F1 |
|------|----|----|----|-----------|--------|-----|
| DEL | 0 | 0 | 2 | — | 0.0% | — |
| DUP | 0 | 0 | 2 | — | 0.0% | — |

---

## 4. Analysis

### 4.1 WGS (10× coverage)

- **Recall 100 %** across all length classes — every CNV is detected regardless
  of size (60 kb → 500 kb).
- **Precision 80 %** — exactly one false positive per class.  All three FPs are
  `chrY:0–1 M` called as DUP (CN = 3), a known CNVkit artifact from autosex
  inference on synthetic data where chrY coverage is sparse and mis‑normalised.
- DEL calls are perfect (100 % precision); all FPs are DUPs.
- The pipeline is **highly reliable for WGS benchmarking** — the chrY FP is
  systematic and can be filtered by masking chrY.

### 4.2 vdWGS (10× on‑target / 1× background)

- **Recall 100 %** for 500 kb and 100 kb CNVs.
- **Recall 0 %** for 60 kb CNVs — these are too small relative to the 20 kb bin
  size at 1× background coverage to produce a statistically significant
  segmentation.
- **Precision 57–67 %** — false positives arise from noise in the sparse
  background coverage and from chrY mis‑normalisation.
- The vdWGS pipeline achieves its design goal of detecting CNVs in off‑target
  regions for medium and large events; small events (≤ 60 kb at 1× background)
  remain below the detection limit of CNVkit alone.

### 4.3 Key technical findings

1. **`--drop-outliers 10` is detrimental for vdWGS.**  This CNVkit default
   discards bins with genuine CNV signal (log₂ ratio ≈ −1.0) in sparse
   background regions.  Removing it restores sensitivity.
2. **WGS‑style whole‑genome binning outperforms target/antitarget splitting for
   vdWGS.**  Uniform bins across the full BAM allow CBS to detect CNVs in both
   on‑target and off‑target regions.  Target/antitarget mode restricts
   high‑resolution bins to ROI regions, leaving off‑targets at coarse (50 kb+)
   resolution.
3. **Permissive CBS threshold (0.001) is required** for low‑coverage background
   — the default `1e-5` is far too strict for 1× depth.

### 4.4 Remaining limitations

- **60 kb CNVs in vdWGS** are undetectable by CNVkit at 1× background with
  20 kb bins.  QDNASeq (operating at coarser, e.g. 50 kb, binning with
  dedicated low‑coverage normalisation) may recover these.
- **chrY false positives** affect both WGS and vdWGS.  Filtering chrY from the
  reference, or supplying explicit sex, would eliminate them.
- **Small sample size** (4 samples per class) limits statistical power; false
  positive rates may improve with larger pools.

---

## 5. Scripts

| Script | Purpose |
|--------|---------|
| `make_test_dataset.py` | Generate synthetic CNV test BAMs + ground‑truth BEDs |
| `run_benchmark.py` | Run CNVkit pooled‑mode on a dataset, compute metrics |
| `verify_test_dataset.py` | Validate dataset structure and coverage levels |
| `test_dataset_config.ini` | INI configuration for `make_test_dataset.py` |
| `make_test_dataset_docs.md` | Documentation for dataset generation |

### Usage

```bash
# Generate a test dataset
python make_test_dataset.py -c test_dataset_config.ini -o out_dataset \
  --target-read-depth 10 --vdwgs --offtarg-read-depth 1

# Verify coverage
python verify_test_dataset.py -d out_dataset -t target_regions.bed

# Run CNVkit benchmark
python run_benchmark.py -d out_dataset -t target_regions.bed \
  --threads 8 --vdwgs-threshold 0.001

# Report written to: out_dataset/benchmark_report.md
```
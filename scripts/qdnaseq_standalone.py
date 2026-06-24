#!/usr/bin/env python3
"""Off-target CNV caller using mosdepth binning + permissive CBS-like segmentation.

Replaces QDNASeq for vdWGS off-target CNV detection when the full QDNASeq R
annotation stack is unavailable.  Operates on the same principle: coarse bins
across the whole genome, target regions masked, median normalisation, and
segmentation by finding runs of consecutive bins above/below a log2 threshold.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path


def _fai_chrom_lengths(fai_path: str) -> dict[str, int]:
    lengths = {}
    with open(fai_path) as f:
        for line in f:
            parts = line.strip().split("\t")
            lengths[parts[0]] = int(parts[1])
    return lengths


def _create_bins(fai_path: str, bin_size: int, exclude_bed: str | None = None
                 ) -> str:
    """Create a BED file of uniform bins across all chromosomes in the FASTA
    index, optionally excluding bins overlapping *exclude_bed*.

    Returns path to the bin BED file.
    """
    lengths = _fai_chrom_lengths(fai_path)
    bin_bed = tempfile.NamedTemporaryFile(
        suffix=".bed", delete=False, mode="w"
    )

    for chrom, clen in lengths.items():
        chrom_clean = chrom  # keep original name from FASTA (e.g. "chr1")
        for start in range(0, clen, bin_size):
            end = min(start + bin_size, clen)
            if end - start < bin_size // 2:
                continue
            bin_bed.write(f"{chrom_clean}\t{start}\t{end}\n")
    bin_bed.close()

    if exclude_bed and os.path.isfile(exclude_bed) and os.path.getsize(exclude_bed) > 0:
        # Subtract exclusion regions
        clean_bed = tempfile.NamedTemporaryFile(
            suffix=".bed", delete=False
        )
        clean_bed.close()
        subprocess.run(
            ["bedtools", "subtract", "-a", bin_bed.name, "-b", exclude_bed],
            stdout=open(clean_bed.name, "w"), check=True,
        )
        os.unlink(bin_bed.name)
        return clean_bed.name
    return bin_bed.name


def _mosdepth_coverage(bam: str, bin_bed: str) -> dict[tuple, float]:
    """Run mosdepth on *bam* with *bin_bed* as window file, parse mean coverage.

    Returns dict mapping (chrom, start, end) → mean_coverage.
    """
    prefix = tempfile.NamedTemporaryFile(suffix=".mosdepth").name
    subprocess.run(
        ["mosdepth", "-n", "-b", bin_bed, prefix, bam],
        check=True, capture_output=True,
    )

    # mosdepth writes per-region coverage to prefix.regions.bed.gz
    regions_file = prefix + ".regions.bed.gz"
    coverage = {}
    if os.path.isfile(regions_file):
        import gzip
        with gzip.open(regions_file, "rt") as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 4:
                    continue
                chrom, start, end, mean_str = parts[0], parts[1], parts[2], parts[3]
                try:
                    cov = float(mean_str)
                except ValueError:
                    continue
                coverage[(chrom, int(start), int(end))] = cov
    # Cleanup
    for f in Path(prefix).parent.glob(Path(prefix).name + "*"):
        f.unlink(missing_ok=True)
    return coverage


def _segment(bins_coverage: list[tuple[str, int, int, float]],
             log2_threshold: float = 0.25) -> list[dict]:
    """Simple run-based segmentation.

    Groups consecutive bins where |log2_ratio| > threshold, merges into
    contiguous DEL or DUP calls.

    *bins_coverage*: list of (chrom, start, end, log2_ratio), sorted by position.
    """
    if not bins_coverage:
        return []

    calls = []
    in_seg = False
    seg_chrom, seg_start, seg_end, seg_type = None, None, None, None
    seg_sum, seg_n = 0.0, 0

    for chrom, start, end, lr in bins_coverage:
        abs_lr = abs(lr)
        ctype = "Deletion" if lr < 0 else "Duplication"

        if abs_lr > log2_threshold:
            if not in_seg:
                seg_chrom, seg_start, seg_end = chrom, start, end
                seg_type = ctype
                seg_sum, seg_n = lr, 1
                in_seg = True
            elif chrom == seg_chrom and ctype == seg_type:
                # Extend segment
                seg_end = end
                seg_sum += lr
                seg_n += 1
            else:
                # Flush previous segment, start new
                calls.append({
                    "chrom": seg_chrom, "start": seg_start, "end": seg_end,
                    "call": seg_type, "seg_mean_log2": seg_sum / seg_n,
                })
                seg_chrom, seg_start, seg_end = chrom, start, end
                seg_type = ctype
                seg_sum, seg_n = lr, 1
        else:
            if in_seg:
                calls.append({
                    "chrom": seg_chrom, "start": seg_start, "end": seg_end,
                    "call": seg_type, "seg_mean_log2": seg_sum / seg_n,
                })
                in_seg = False

    if in_seg:
        calls.append({
            "chrom": seg_chrom, "start": seg_start, "end": seg_end,
            "call": seg_type, "seg_mean_log2": seg_sum / seg_n,
        })

    return calls


def run_qdnaseq_like(bams: list[str], ref_fai: str, exclude_bed: str,
                     out_dir: str, bin_kb: int = 50,
                     log2_threshold: float = 0.25) -> dict[str, str]:
    """Run off-target CNV detection on *bams*.

    Returns dict mapping sample basename → path to output BED file.
    """
    os.makedirs(out_dir, exist_ok=True)

    bin_size = bin_kb * 1000
    bin_bed = _create_bins(ref_fai, bin_size, exclude_bed)
    print(f"  Bins created: {bin_bed}")

    results = {}
    for bam in bams:
        bam_path = Path(bam)
        base = bam_path.stem
        sample_idx = bam_path.parent.name  # e.g. "3"
        base_clean = f"sample{sample_idx}"

        # 1. Coverage per bin
        cov = _mosdepth_coverage(bam, bin_bed)
        if not cov:
            print(f"  [SKIP] {base}: no coverage data")
            continue

        # 2. Normalise: log2(observed / median)
        values = list(cov.values())
        non_zero = [v for v in values if v > 0]
        if not non_zero:
            print(f"  [SKIP] {base}: all zero coverage")
            continue
        median_cov = sorted(non_zero)[len(non_zero) // 2]

        # 3. Build sorted list of (chrom, start, end, log2_ratio)
        bins_data = []
        for (chrom, start, end), c in sorted(cov.items()):
            if c <= 0:
                continue
            lr = _safe_log2(c / median_cov)
            bins_data.append((chrom, start, end, lr))

        # 4. Segment
        calls = _segment(bins_data, log2_threshold)

        # 5. Export BED
        out_bed = os.path.join(out_dir, f"{base_clean}_offtarget.bed")
        with open(out_bed, "w") as f:
            for call in calls:
                f.write(
                    f"{call['chrom']}\t{call['start']}\t{call['end']}\t"
                    f"offtarget\t{call['call']}\t{call['seg_mean_log2']:.4f}\n"
                )
        results[sample_idx] = out_bed
        print(f"  {base_clean}: {len(calls)} calls → {out_bed}")

    # Clean up bin BED
    try:
        os.unlink(bin_bed)
    except OSError:
        pass

    return results


def _safe_log2(x: float) -> float:
    import math
    if x <= 0:
        return -10.0
    return math.log2(x)


if __name__ == "__main__":
    # Quick test
    ref_fai = sys.argv[1] if len(sys.argv) > 1 else "hg19_1M.fa.fai"
    exclude = sys.argv[2] if len(sys.argv) > 2 else "/tmp/roi_padded.bed"
    bam = sys.argv[3] if len(sys.argv) > 3 else "test_chi/100kb/1/sample_vardepth.bam"
    run_qdnaseq_like([bam], ref_fai, exclude, "/tmp/offtarget_test")
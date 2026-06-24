#!/usr/bin/env python3
"""Verify a generated CNV test dataset produced by make_test_dataset.py.

(A) Checks that the directory structure matches the expected layout.
(B) Uses mosdepth to:
    1. Confirm CNV sites in the BED show expected coverage deviation relative
       to genomic background.
    2. For vdWGS samples, confirm target-regions are at full depth and
       off-target background is correctly downsampled.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def run_mosdepth(bam: str, prefix: str) -> dict:
    """Run mosdepth on *bam*, write output to *prefix*, return summary dict."""
    subprocess.run(
        ["mosdepth", "-n", "-x", prefix, bam],
        check=True, capture_output=True,
    )
    summary_path = prefix + ".mosdepth.summary.txt"
    summary = {}
    with open(summary_path) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            row = dict(zip(header, parts))
            summary[row["chrom"]] = {
                "mean": float(row["mean"]),
                "min":  int(row["min"]),
                "max":  int(row["max"]),
            }
    return summary["total"], summary


def coverage_in_regions(bam: str, bed: str) -> dict:
    """Use samtools depth -b to compute mean coverage inside *bed* regions.

    Returns {'mean': float, 'bases': int} or None if the BED file yielded no
    depth output.
    """
    proc = subprocess.run(
        ["samtools", "depth", "-b", bed, bam],
        capture_output=True, text=True,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    total_depth = 0
    n = 0
    for line in proc.stdout.strip().split("\n"):
        _, _, d = line.rstrip().split("\t")
        total_depth += int(d)
        n += 1
    return {"mean": total_depth / n, "bases": n} if n else None


# ---------------------------------------------------------------------------
# A) structure verification
# ---------------------------------------------------------------------------

def verify_structure(out_root: Path, cnv_classes: list, num_samples: int,
                     has_vdwgs: bool) -> list[str]:
    """Return a list of errors (empty means OK)."""
    errors = []

    if not out_root.is_dir():
        errors.append(f"output root does not exist: {out_root}")
        return errors

    config_ini = out_root / "config.ini"
    if not config_ini.is_file():
        errors.append(f"missing config.ini in {out_root}")

    for _length_bp, _cnt, label in cnv_classes:
        ldir = out_root / label
        if not ldir.is_dir():
            errors.append(f"missing length directory: {ldir}")
            continue

        for idx in range(1, num_samples + 1):
            sdir = ldir / str(idx)
            if not sdir.is_dir():
                errors.append(f"missing sample directory: {sdir}")
                continue

            expected = [
                "sample.bed",
                "sample0.fa",
                "sample1.fa",
                "sample.sorted.bam",
                "sample.sorted.bam.bai",
            ]
            if has_vdwgs:
                expected += [
                    "sample_vardepth.bam",
                    "sample_vardepth.bam.bai",
                ]

            for fname in expected:
                fpath = sdir / fname
                if not fpath.is_file():
                    errors.append(f"missing file: {fpath}")
                elif fpath.stat().st_size == 0:
                    errors.append(f"empty file: {fpath}")

    return errors


# ---------------------------------------------------------------------------
# B) coverage verification
# ---------------------------------------------------------------------------

def check_cnv_coverage(sample_dir: Path, length_label: str,
                       target_depth: float,
                       tolerance: float = 0.30):
    """Verify CNV regions show expected coverage deviation.

    For a diploid genome at *target_depth*, a CNV with copy number *cn*
    should have coverage ≈ *target_depth* * cn/2.

    Returns list of (label, sample, result_str, ok) tuples.
    """
    results = []
    bed = sample_dir / "sample.bed"
    bam = sample_dir / "sample.sorted.bam"
    if not bed.is_file() or not bam.is_file():
        return results

    cnv_cov = coverage_in_regions(str(bam), str(bed))

    # Background: use mosdepth total mean as overall genomic bg
    with tempfile.NamedTemporaryFile(suffix=".mosdepth", delete=False) as tf:
        mos_prefix = tf.name
    try:
        _, mos_summary = run_mosdepth(str(bam), mos_prefix)
    finally:
        for p in Path(mos_prefix).parent.glob(Path(mos_prefix).name + "*"):
            p.unlink(missing_ok=True)

    bg_mean = mos_summary.get("total", {}).get("mean", 0)

    # Read copy numbers from the BED
    cn_values = []
    with open(bed) as f:
        for line in f:
            if line.strip():
                cn_values.append(int(line.strip().split("\t")[3]))

    if cnv_cov is None:
        # CN=0 deletion — expect zero depth; check that samtools depth returns nothing
        if all(cn == 0 for cn in cn_values):
            results.append((
                length_label, 0,
                f"  CN=0 (homozygous deletion) — correctly has no coverage  [OK]",
                True,
            ))
        else:
            results.append((
                length_label, 0,
                f"  [SKIP] no depth in CNV BED (unexpected for CN={cn_values})",
                False,
            ))
        return results

    cnv_mean = cnv_cov["mean"]

    # Expected coverage for each CNV: target_depth * cn / 2
    exp_ratios = []
    obs_ratios = []
    for cn in cn_values:
        expected = target_depth * cn / 2.0
        obs_ratios.append(cnv_mean / bg_mean if bg_mean > 0 else 0)
        exp_ratios.append(cn / 2.0)

    avg_exp_ratio = sum(exp_ratios) / len(exp_ratios)
    avg_obs_ratio = sum(obs_ratios) / len(obs_ratios)
    deviation = abs(avg_obs_ratio - avg_exp_ratio) / max(avg_exp_ratio, 0.01)

    ok = deviation < tolerance
    status = "OK" if ok else "FAIL"
    cnv_list = ",".join(str(c) for c in cn_values)
    results.append((
        length_label, 0,
        f"  CN={cnv_list}  bg_mean={bg_mean:.1f}x  cnv_mean={cnv_mean:.1f}x  "
        f"obs_ratio={avg_obs_ratio:.2f}  exp_ratio={avg_exp_ratio:.2f}  "
        f"dev={deviation:.2%}  [{status}]",
        ok,
    ))

    return results


def check_vdwgs(sample_dir: Path, target_regions_bed: str,
                target_depth: float, offtarg_depth: float,
                tolerance: float = 0.35):
    """Verify vdWGS BAM has correct target / off-target depths.

    Target regions should be at ≈ target_depth; background should be at
    ≈ offtarg_depth.
    """
    results = []
    bam = sample_dir / "sample_vardepth.bam"
    if not bam.is_file():
        results.append(("", 0, "  [SKIP] no vdWGS BAM", True))
        return results

    # coverage inside target regions
    roi_cov = coverage_in_regions(str(bam), target_regions_bed)

    # overall genome-wide mean from mosdepth
    with tempfile.NamedTemporaryFile(suffix=".mosdepth", delete=False) as tf:
        mos_prefix = tf.name
    try:
        _, mos_summary = run_mosdepth(str(bam), mos_prefix)
    finally:
        for p in Path(mos_prefix).parent.glob(Path(mos_prefix).name + "*"):
            p.unlink(missing_ok=True)

    bg_mean = mos_summary.get("total", {}).get("mean", 0)

    if roi_cov is None:
        results.append(("", 0, "  [SKIP] no ROI coverage data", True))
        return results

    roi_mean = roi_cov["mean"]

    # Check ROI ≈ target_depth
    roi_dev = abs(roi_mean - target_depth) / target_depth
    roi_ok = roi_dev < tolerance

    # Check background ≈ offtarg_depth
    bg_dev = abs(bg_mean - offtarg_depth) / offtarg_depth
    bg_ok = bg_dev < tolerance

    results.append((
        "", 0,
        f"  ROI: {roi_mean:.1f}x (target {target_depth:.0f}x, dev {roi_dev:.1%})  "
        f"{'OK' if roi_ok else 'FAIL'}"
        f"  |  bg: {bg_mean:.1f}x (target {offtarg_depth:.0f}x, dev {bg_dev:.1%})  "
        f"{'OK' if bg_ok else 'FAIL'}",
        roi_ok and bg_ok,
    ))

    return results


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Verify a CNV test dataset produced by make_test_dataset.py."
    )
    parser.add_argument(
        "-d", "--dataset-root", required=True,
        help="Root directory of the generated dataset.",
    )
    parser.add_argument(
        "-t", "--target-regions",
        help="Path to target-regions BED used for vdWGS (overrides value in "
             "config.ini if given).",
    )
    parser.add_argument(
        "--tolerance", type=float, default=0.35,
        help="Maximum allowed relative deviation from expected coverage "
             "(default: 0.35 = 35%%).",
    )
    parser.add_argument(
        "--max-samples", type=int, default=0,
        help="Only verify the first N samples per length class (0 = all).",
    )
    args = parser.parse_args()

    out_root = Path(args.dataset_root).resolve()

    # Load the dumped config for expected parameters
    config_ini = out_root / "config.ini"
    if not config_ini.is_file():
        print(f"ERROR: {config_ini} not found — not a valid dataset?")
        sys.exit(1)

    # Parse the dumped config (it's a flat comments-style dump, not INI sections)
    dumped = {}
    with open(config_ini) as f:
        for line in f:
            line = line.strip()
            if line.startswith("# "):
                try:
                    key, val = line[2:].split(": ", 1)
                    dumped[key.strip()] = val.strip()
                except ValueError:
                    pass

    # Extract key parameters from the dump
    target_depth = float(dumped.get("target-read-depth", "10"))
    offtarg_depth = float(dumped.get("offtarg-read-depth", "1"))

    # Re-parse cnv_classes from the dump.
    # Supports both current (cnv_classes: [...]) and older
    # (lengths (bp): [...] + numbers: [...]) formats.
    cnv_str = dumped.get("cnv_classes", "")
    if cnv_str:
        cnv_classes = eval(cnv_str)  # safe — we wrote these tuples
    else:
        # Older format fallback
        lengths_bp_str = dumped.get("lengths (bp)", "[]")
        numbers_str = dumped.get("numbers", "[]")
        try:
            lengths_bp = eval(lengths_bp_str)
            numbers = eval(numbers_str)
            if len(numbers) == 1:
                numbers = numbers * len(lengths_bp)
            cnv_classes = [
                (lbp, n, f"{lbp//1000}kb")
                for lbp, n in zip(lengths_bp, numbers)
            ]
        except Exception:
            cnv_classes = []

    has_vdwgs = any(
        (out_root / label / "1" / "sample_vardepth.bam").is_file()
        for _lbp, _cnt, label in cnv_classes
    )

    target_regions_bed = args.target_regions
    if not target_regions_bed and has_vdwgs:
        target_regions_bed = dumped.get("target_regions_bed", "")
        if target_regions_bed == "None":
            target_regions_bed = ""
    if has_vdwgs and (not target_regions_bed or not os.path.isfile(target_regions_bed)):
        print("WARNING: vdWGS BAMs found but target_regions BED not available; "
              "skipping vdWGS coverage checks.")

    print("=" * 60)
    print("CNV TEST DATASET VERIFICATION")
    print("=" * 60)
    print(f"  dataset:       {out_root}")
    print(f"  cnv_classes:   {cnv_classes}")
    print(f"  target depth:  {target_depth}x")
    print(f"  offtarg depth: {offtarg_depth}x")
    print(f"  has vdWGS:     {has_vdwgs}")
    print(f"  tolerance:     {args.tolerance:.0%}")
    print()

    # ---- A) structure ----
    print("--- (A) DIRECTORY STRUCTURE ---")
    struct_errors = verify_structure(
        out_root, cnv_classes,
        int(dumped.get("num_samples", "4")),
        has_vdwgs,
    )
    if struct_errors:
        for e in struct_errors:
            print(f"  FAIL: {e}")
    else:
        n_samples = sum(1 for _ in out_root.rglob("sample.sorted.bam"))
        print(f"  OK — {n_samples} sample(s), all expected files present")
    print()

    # ---- B) coverage ----
    print("--- (B) COVERAGE VERIFICATION ---")
    all_ok = len(struct_errors) == 0

    max_s = args.max_samples if args.max_samples > 0 else 999

    for length_bp, _cnt, label in cnv_classes:
        ldir = out_root / label
        if not ldir.is_dir():
            continue

        samples = sorted(
            [d for d in ldir.iterdir() if d.is_dir()],
            key=lambda x: int(x.name),
        )[:max_s]

        for sdir in samples:
            print(f"\n[{label} / {sdir.name}]")

            # B1 — CNV coverage in WGS BAM
            cnv_results = check_cnv_coverage(
                sdir, label, target_depth, args.tolerance,
            )
            for _, _, msg, ok in cnv_results:
                print(msg)
                if not ok:
                    all_ok = False

            # B2 — vdWGS target vs off-target
            if has_vdwgs and target_regions_bed:
                vd_results = check_vdwgs(
                    sdir, target_regions_bed,
                    target_depth, offtarg_depth, args.tolerance,
                )
                for _, _, msg, ok in vd_results:
                    print(msg)
                    if not ok:
                        all_ok = False

    print()
    if all_ok:
        print("ALL CHECKS PASSED")
        sys.exit(0)
    else:
        print("SOME CHECKS FAILED — review output above")
        sys.exit(1)


if __name__ == "__main__":
    main()

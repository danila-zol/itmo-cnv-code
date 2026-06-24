import argparse
import configparser
import os
import subprocess

import numpy as np
from pathlib import Path

from gen_cnvs import CnvGenerator


def _kbp2bp(i):
    """kilobases to bases"""
    return i * 1000


def _parse_numeric_list(s, conversion, sep=","):
    """Parse a comma-separated string into a list of converted values."""
    return list(map(conversion, s.split(sep))) if s else None


def _optional_numeric_list(value, conversion):
    """Parse a possibly-empty string; return None if empty/None."""
    if value is None or value.strip() == "":
        return None
    return _parse_numeric_list(value, conversion)


def load_config(config_path: str) -> dict:
    """Load common CNV generation parameters from an INI file.

    Returns a dict with keys matching CnvGenerator keyword arguments plus
    any extra pipeline settings.
    """
    cfg = configparser.ConfigParser()
    cfg.read(config_path)

    config = {}

    # Reference
    config["ref_fasta_path"] = cfg.get("reference", "fasta")

    # Chromosomes
    chrom_str = cfg.get("chromosomes", "list", fallback="")
    config["chrom"] = [c.strip() for c in chrom_str.split(",") if c.strip()] if chrom_str.strip() else None

    # Chromosome probabilities
    config["pvals"] = _optional_numeric_list(cfg.get("chromosome_probabilities", "pvals", fallback=""), float)

    # Region filters
    config["blacklist_bed"] = cfg.get("regions", "blacklist_bed", fallback="")
    config["whitelist_bed"] = cfg.get("regions", "whitelist_bed", fallback="")
    if not config["blacklist_bed"]:
        config["blacklist_bed"] = None
    if not config["whitelist_bed"]:
        config["whitelist_bed"] = None

    # CNV length classes — each defines a separate output directory
    lengths_kb = _parse_numeric_list(cfg.get("cnv", "lengths", fallback="500"), int)
    numbers = _parse_numeric_list(cfg.get("cnv", "numbers", fallback="1"), int)
    num_samples = cfg.getint("cnv", "num_samples", fallback=4)

    if len(numbers) == 1:
        numbers = numbers * len(lengths_kb)
    if len(lengths_kb) != len(numbers):
        raise ValueError(
            f"[cnv] lengths ({len(lengths_kb)} entries) and numbers "
            f"({len(numbers)} entries) must have the same length"
        )

    config["cnv_classes"] = [
        (_kbp2bp(l_kb), n, f"{l_kb}kb")
        for l_kb, n in zip(lengths_kb, numbers)
    ]
    config["num_samples"] = num_samples

    # CNV types and distribution
    config["cn_types"] = _optional_numeric_list(cfg.get("cnv", "types", fallback=""), int)
    config["cn_dist"] = _optional_numeric_list(cfg.get("cnv", "dist", fallback=""), float)

    # vdWGS target regions (BED)
    config["target_regions_bed"] = cfg.get("vdwgs", "target_regions", fallback="")
    if not config["target_regions_bed"]:
        config["target_regions_bed"] = None

    # RNG
    config["rng_state"] = cfg.getint("rng", "seed", fallback=42)

    return config


def _generate_vardepth_bam(wgs_bam: str, roi_bed: str, output_bam: str,
                           target_depth: float, offtarg_depth: float,
                           rng_seed: int) -> None:
    """Generate a variable-depth WGS BAM by downsampling off-target regions.

    Splits the WGS BAM into ROI (reads overlapping *roi_bed*) and background,
    downsamples the background to *offtarg_depth* while keeping ROIs at full
    *target_depth*, then merges everything back.

    The logic mirrors test_data/500kb/vd.sh.
    """
    if offtarg_depth >= target_depth:
        # Nothing to do — just symlink the WGS BAM
        os.symlink(os.path.basename(wgs_bam), output_bam)
        subprocess.run(["samtools", "index", output_bam], check=True)
        print("  off-target depth >= target depth, skipping downsampling")
        return

    fraction = offtarg_depth / target_depth
    # samtools view -s expects SEED.FRACTION (int part = seed, frac part = proportion)
    downsample_factor = f"{rng_seed}.{str(fraction).split('.')[-1]}"

    roi_bam = output_bam + ".roi_full.bam"
    bg_bam = output_bam + ".background_full.bam"
    bg_down = output_bam + ".background_downsampled.bam"

    try:
        print(f"  Splitting BAM into ROI and background...")
        subprocess.run([
            "samtools", "view", "-b",
            "-L", roi_bed,
            "-U", bg_bam,
            wgs_bam,
            "-o", roi_bam,
        ], check=True)

        print(f"  Downsampling background (factor={downsample_factor})...")
        subprocess.run([
            "samtools", "view", "-b",
            "-s", downsample_factor,
            bg_bam,
            "-o", bg_down,
        ], check=True)

        print(f"  Merging ROI + downsampled background...")
        subprocess.run([
            "samtools", "merge",
            "-c", "-f",
            output_bam,
            roi_bam,
            bg_down,
        ], check=True)

        print(f"  Indexing...")
        subprocess.run(["samtools", "index", output_bam], check=True)

    finally:
        for tmp in (roi_bam, bg_bam, bg_down):
            if os.path.exists(tmp):
                os.remove(tmp)


def do_run(args, common_config: dict):
    """Generate the test dataset.

    Creates one directory per CNV length class (e.g. ``500kb/``).  Inside,
    *num_samples* replicate samples are generated, each receiving only CNVs
    of that single length — the count is taken from the *numbers* config.

    This layout lets callers be benchmarked separately per length class.
    """
    out_root = Path(args.out_dir).resolve()
    if out_root.exists():
        print("Output directory exists. Refusing to overwrite.")
        exit(1)

    out_root.mkdir(parents=True)

    cnv_classes = common_config["cnv_classes"]
    num_samples = common_config["num_samples"]

    # Save the effective config for reproducibility
    config_dump = out_root / "config.ini"
    with open(config_dump, "w") as f:
        f.write(f"# Generated test dataset configuration\n")
        f.write(f"# cnv_classes: {cnv_classes}\n")
        f.write(f"# num_samples: {num_samples}\n")
        f.write(f"# target-read-depth: {args.target_read_depth}\n")
        f.write(f"# offtarg-read-depth: {args.offtarg_read_depth}\n")
        for k, v in common_config.items():
            f.write(f"# {k}: {v}\n")

    # --- vdWGS validation ---
    if args.vdwgs:
        if not common_config["target_regions_bed"]:
            print("Error: --vdwgs requires 'target_regions' in the [vdwgs] section of the config.")
            exit(1)
        if not (0 < args.offtarg_read_depth < args.target_read_depth):
            print("Error: --vdwgs requires 0 < --offtarg-read-depth < --target-read-depth.")
            exit(1)
        if not os.path.isfile(common_config["target_regions_bed"]):
            print(f"Error: target regions BED not found: {common_config['target_regions_bed']}")
            exit(1)

    do_vdwgs = args.vdwgs
    roi_bed = common_config["target_regions_bed"]

    for length_bp, cnv_count, length_label in cnv_classes:
        length_dir = out_root / length_label
        length_dir.mkdir(exist_ok=True)

        # Every sample in this class gets the same variants_matrix:
        # {cnv_count} CNVs, all exactly {length_bp} bp long
        variants_matrix = np.array([[length_bp, cnv_count]])

        for sample_idx in range(1, num_samples + 1):
            sample_dir = length_dir / str(sample_idx)
            sample_dir.mkdir(exist_ok=True)
            prefix = str(sample_dir / "sample")

            print(f"\n{'='*60}")
            print(f"Processing {length_label} / sample {sample_idx}/{num_samples}")
            print(f"  {cnv_count} CNV(s) × {length_bp//1000} kb")
            print(f"  prefix: {prefix}")
            print(f"{'='*60}")

            sample_seed = common_config["rng_state"] + length_bp + sample_idx

            generator = CnvGenerator(
                ref_fasta_path=common_config["ref_fasta_path"],
                variants_matrix=variants_matrix,
                chrom=common_config["chrom"],
                blacklist_bed=common_config["blacklist_bed"],
                whitelist_bed=common_config["whitelist_bed"],
                pvals=common_config["pvals"],
                rng_state=sample_seed,
                cn_dist=common_config["cn_dist"],
                cn_types=common_config["cn_types"],
                no_cnv=False,
            )

            # --- WGS generation ---
            generator.generate_cnvs()
            generator.dump_cnv_file(prefix + ".bed")

            generator.generate_mutated_reference(
                prefix + "0.fa",
                prefix + "1.fa",
            )
            generator.generate_reads(prefix, args.target_read_depth)
            generator.generate_and_process_bam(prefix)
            generator.cleanup()

            # --- vdWGS generation ---
            if do_vdwgs:
                wgs_bam = prefix + ".sorted.bam"
                vdwgs_bam = str(sample_dir / "sample_vardepth.bam")
                print(f"  Generating vdWGS BAM...")
                _generate_vardepth_bam(
                    wgs_bam=wgs_bam,
                    roi_bed=roi_bed,
                    output_bam=vdwgs_bam,
                    target_depth=args.target_read_depth,
                    offtarg_depth=args.offtarg_read_depth,
                    rng_seed=sample_seed,
                )

    print(f"\nDone. Dataset written to {out_root}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate a test dataset of CNV samples for benchmarking."
    )
    parser.add_argument(
        "-c", "--config",
        required=True,
        help="Path to INI configuration file with common CnvGenerator parameters.",
    )
    parser.add_argument(
        "-o", "--out-dir",
        type=str,
        required=True,
        help="Output directory for the generated dataset.",
    )
    parser.add_argument(
        "--target-read-depth",
        type=float,
        default=10.0,
        help="Total sequencing depth for simulated reads (default: 10).",
    )
    parser.add_argument(
        "--vdwgs",
        action="store_true",
        default=False,
        help="Generate variable-depth WGS BAMs for each sample. "
             "Requires 'target_regions' in the [vdwgs] section of the INI config "
             "and a valid --offtarg-read-depth.",
    )
    parser.add_argument(
        "--offtarg-read-depth",
        type=float,
        default=1.0,
        help="Read depth for off-target (background) regions in the vdWGS BAM. "
             "Only used together with --vdwgs. "
             "Must be > 0 and < --target-read-depth (default: 1).",
    )

    args = parser.parse_args()

    common_config = load_config(args.config)
    do_run(args, common_config)

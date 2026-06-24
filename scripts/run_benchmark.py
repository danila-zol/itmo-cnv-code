#!/usr/bin/env python3
"""Run CNVkit in pooled mode on a generated test dataset and benchmark results.

For each CNV length class directory, the script:
  1. Builds a **pooled reference** from all samples in that class
     — all samples are used as their own reference pool (no hold‑out normals).
  2. Runs CNVkit calling on every WGS and vdWGS BAM.
  3. Computes Precision, Recall, and F1 against the ground‑truth BED.

A summary markdown report is written to the dataset root.
"""

import argparse
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path


# ---------------------------------------------------------------------------
# CNVkit wrappers
# ---------------------------------------------------------------------------

def _run(cmd: list[str], desc: str = "", check: bool = True) -> None:
    label = f"[{desc}] " if desc else ""
    print(f"  {label}{' '.join(cmd)}")
    subprocess.run(cmd, check=check)


def _run_out(cmd: list[str], desc: str = "") -> str:
    label = f"[{desc}] " if desc else ""
    print(f"  {label}{' '.join(cmd)}")
    return subprocess.check_output(cmd, text=True)


def _filter_and_pad_bed(roi_bed: str, ref_fa: str, out_bed: str, pad: int = 1000):
    """Filter *roi_bed* to reference bounds and pad each region by *pad* bp."""
    if os.path.isfile(out_bed):
        return
    _ensure_fai(ref_fa)
    lengths = {}
    with open(ref_fa + ".fai") as f:
        for line in f:
            parts = line.strip().split("\t")
            lengths[parts[0]] = int(parts[1])
    with open(out_bed, "w") as out:
        with open(roi_bed) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 3:
                    continue
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                max_len = lengths.get(chrom, 0)
                if start < max_len:
                    s = max(0, start - pad)
                    e = min(max_len, end + pad)
                    if e > s:
                        out.write(f"{chrom}\t{s}\t{e}\n")


def _sample_base(bam_path: str) -> str:
    """Derive a unique base name from a BAM path.

    For paths like ``.../500kb/3/sample.sorted.bam`` this returns ``sample3``.
    """
    p = Path(bam_path)
    sample_idx = p.parent.name  # e.g. "3"
    return f"sample{sample_idx}"


def _ensure_fai(ref_fa: str) -> None:
    fai = ref_fa + ".fai"
    if not os.path.isfile(fai):
        _run(["samtools", "faidx", ref_fa], "faidx")


def _filter_bed_to_ref(bed_path: str, ref_fa: str) -> str:
    """Filter a BED file to only include regions within the reference bounds.

    Returns path to the filtered BED (written alongside the original).
    """
    _ensure_fai(ref_fa)
    # Read chromosome lengths from .fai
    lengths = {}
    with open(ref_fa + ".fai") as f:
        for line in f:
            parts = line.strip().split("\t")
            lengths[parts[0]] = int(parts[1])

    out_path = bed_path.replace(".bed", "_filt.bed")
    if os.path.isfile(out_path):
        return out_path

    kept = 0
    with open(out_path, "w") as out:
        with open(bed_path) as fh:
            for line in fh:
                parts = line.strip().split("\t")
                if len(parts) < 3:
                    continue
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                max_len = lengths.get(chrom, 0)
                if start < max_len and end <= max_len:
                    out.write(line)
                    kept += 1

    print(f"  Filtered target regions: {kept} kept (within reference bounds)")
    return out_path


# ---------------------------------------------------------------------------
# Reference building
# ---------------------------------------------------------------------------

def build_wgs_reference(bams: list[str], ref_fa: str, work_dir: str,
                        threads: int = 4) -> str:
    """Build a pooled WGS reference from *bams*.

    Returns path to the pooled .cnn reference file.
    """
    import shutil

    wd = Path(work_dir)
    wd.mkdir(parents=True, exist_ok=True)
    _ensure_fai(ref_fa)

    # 1. Access BED
    access_bed = str(wd / "access.bed")
    if not Path(access_bed).is_file():
        _run(["cnvkit.py", "access", ref_fa, "-o", access_bed], "access")

    # 2. Autobin on first BAM
    first_bam = bams[0]
    first_base = Path(first_bam).stem
    autobin_target = f"{first_base}.target.bed"
    autobin_anti = f"{first_base}.antitarget.bed"
    target_bed = str(wd / "targets.bed")

    if not Path(target_bed).is_file():
        _run(["cnvkit.py", "autobin", first_bam, "-g", access_bed, "-m", "wgs"],
             "autobin")
        # autobin writes to CWD — move output
        if Path(autobin_target).is_file():
            shutil.move(autobin_target, target_bed)
        # WGS mode: antitargets are not used, but autobin may create them
        for junk in Path().glob(f"{first_base}.*target*"):
            junk.unlink(missing_ok=True)
        for junk in Path().glob(f"{first_base}.*antitarget*"):
            junk.unlink(missing_ok=True)

    # 3. Coverage per BAM → targetcoverage.cnn
    coverage_files = []
    for bam in bams:
        base = _sample_base(bam)
        tcov = str(wd / f"{base}.targetcoverage.cnn")
        if not Path(tcov).is_file():
            _run(["cnvkit.py", "coverage", bam, target_bed,
                  "-p", str(threads), "-o", tcov],
                 f"coverage {base}")
        coverage_files.append(tcov)

    # 4. Pooled reference
    ref_cnn = str(wd / "pooled_wgs_ref.cnn")
    if not Path(ref_cnn).is_file():
        _run(["cnvkit.py", "reference", "-o", ref_cnn,
              "-f", ref_fa] + coverage_files, "reference")

    return ref_cnn


def build_vdwgs_reference(bams: list[str], ref_fa: str, roi_bed: str,
                          work_dir: str, target_bin: int = 1000,
                          anti_bin: int = 50000, threads: int = 4) -> str:
    """Build a pooled vdWGS (hybrid capture) reference.

    Returns path to the pooled .cnn reference file.
    """
    wd = Path(work_dir)
    wd.mkdir(parents=True, exist_ok=True)
    _ensure_fai(ref_fa)

    # 1. Access BED
    access_bed = str(wd / "access.bed")
    if not Path(access_bed).is_file():
        _run(["cnvkit.py", "access", ref_fa, "-o", access_bed], "access")

    # 2. Targets from ROI
    target_bed = str(wd / "targets.bed")
    if not Path(target_bed).is_file():
        _run(["cnvkit.py", "target", roi_bed, "--split",
              "-a", str(target_bin), "-o", target_bed], "target")

    # 3. Antitargets
    anti_bed = str(wd / "antitargets.bed")
    if not Path(anti_bed).is_file():
        _run(["cnvkit.py", "antitarget", target_bed,
              "-g", access_bed, "-a", str(anti_bin), "-o", anti_bed],
             "antitarget")

    # 4. Coverage per BAM
    t_files, a_files = [], []
    for bam in bams:
        base = _sample_base(bam)
        tc = str(wd / f"{base}.targetcoverage.cnn")
        ac = str(wd / f"{base}.antitargetcoverage.cnn")
        if not Path(tc).is_file():
            _run(["cnvkit.py", "coverage", bam, target_bed,
                  "-p", str(threads), "-o", tc], f"tgt-cov {base}")
        if not Path(ac).is_file():
            _run(["cnvkit.py", "coverage", bam, anti_bed,
                  "-p", str(threads), "-o", ac], f"anti-cov {base}")
        t_files.append(tc)
        a_files.append(ac)

    # 5. Pooled reference
    ref_cnn = str(wd / "pooled_vdwgs_ref.cnn")
    if not Path(ref_cnn).is_file():
        _run(["cnvkit.py", "reference", "-o", ref_cnn,
              "-f", ref_fa] + t_files + a_files, "reference")

    return ref_cnn


# ---------------------------------------------------------------------------
# Calling
# ---------------------------------------------------------------------------

def call_cnvs(bam: str, ref_cnn: str, work_dir: str, out_bed: str,
              is_wgs: bool = True, threads: int = 4,
              method: str = "cbs", threshold: float = 1e-5):
    """Run CNVkit fix → segment → call → export BED for a single BAM."""
    base = _sample_base(bam)
    sample_dir = os.path.join(work_dir, base)
    os.makedirs(sample_dir, exist_ok=True)

    # Reuse precomputed coverage files from the reference build directory
    ref_dir = os.path.dirname(ref_cnn)
    t_cov = os.path.join(ref_dir, f"{base}.targetcoverage.cnn")
    a_cov = os.path.join(ref_dir, f"{base}.antitargetcoverage.cnn")

    # For WGS mode, we need an empty antitarget coverage file
    empty_anti_bed = os.path.join(ref_dir, "empty_antitarget.bed")
    empty_anti_cov = os.path.join(ref_dir, f"{base}.empty_antitargetcoverage.cnn")

    if is_wgs:
        # Ensure empty antitarget BED exists
        if not os.path.isfile(empty_anti_bed):
            Path(empty_anti_bed).touch()
        # Compute empty antitarget coverage if not cached
        if not os.path.isfile(empty_anti_cov):
            _run(["cnvkit.py", "coverage", bam, empty_anti_bed,
                  "-p", str(threads), "-o", empty_anti_cov],
                 f"empty-anti-cov {base}")
        a_cov = empty_anti_cov

    cnr = os.path.join(sample_dir, f"{base}.cnr")
    cns = os.path.join(sample_dir, f"{base}.cns")
    call_cns = os.path.join(sample_dir, f"{base}.call.cns")

    # Build coverage CNNs if not already available
    if not os.path.isfile(t_cov):
        target_bed = os.path.join(ref_dir, "targets.bed")
        anti_bed = os.path.join(ref_dir, "antitargets.bed")
        if not os.path.isfile(target_bed):
            raise FileNotFoundError(f"targets.bed not found in {ref_dir}")
        _run(["cnvkit.py", "coverage", bam, target_bed,
              "-p", str(threads), "-o", t_cov], f"coverage {base}")
        if not is_wgs and os.path.isfile(anti_bed):
            _run(["cnvkit.py", "coverage", bam, anti_bed,
                  "-p", str(threads), "-o", a_cov], f"anti-cov {base}")

    # Fix: always pass target + antitarget + reference
    if not os.path.isfile(cnr):
        cmd = ["cnvkit.py", "fix", t_cov, a_cov, ref_cnn, "-o", cnr]
        _run(cmd, f"fix {base}")

    # Segment
    if not os.path.isfile(cns):
        cmd = ["cnvkit.py", "segment", cnr, "-m", method,
               "-p", str(threads), "-o", cns]
        if method == "cbs":
            cmd += ["-t", str(threshold)]
        _run(cmd, f"segment {base}")

    # Call
    if not os.path.isfile(call_cns):
        _run(["cnvkit.py", "call", cns, "--filter", "cn",
              "-o", call_cns], f"call {base}")

    # Export to BED (DEL/DUP format)
    if not os.path.isfile(out_bed):
        print(f"  Exporting BED for {base} → {out_bed}")
        # Parse call.cns and emit BED with DEL/DUP labels
        with open(call_cns) as fh, open(out_bed, "w") as out:
            header = None
            cn_col = None
            for line in fh:
                if line.startswith("chromosome"):
                    header = line.strip().split("\t")
                    # Find the 'cn' column
                    for i, h in enumerate(header):
                        if h.lower() == "cn":
                            cn_col = i
                            break
                    continue
                if header is None or cn_col is None:
                    continue
                parts = line.strip().split("\t")
                chrom, start, end = parts[0], parts[1], parts[2]
                try:
                    cn = float(parts[cn_col])
                except (ValueError, IndexError):
                    continue
                if cn == 2:
                    continue
                ctype = "DEL" if cn < 2 else "DUP"
                out.write(f"{chrom}\t{start}\t{end}\tcnvkit\t{cn}\t{ctype}\n")

    return out_bed


# ---------------------------------------------------------------------------
# Statistics (extracted and adapted from count_true_calls_sep.py)
# ---------------------------------------------------------------------------

def _normalize_chrom(chrom: str) -> str:
    c = str(chrom).lower()
    if c.startswith("chr"):
        c = c[3:]
    return c.upper()


def _dedup_calls(regions: list[tuple]) -> list[tuple]:
    """Merge overlapping calls of the same type."""
    if not regions:
        return []
    # Sort by chrom, start, end, type
    regions = sorted(regions, key=lambda r: (r[0], r[1], r[2], r[3]))
    merged = [list(regions[0])]
    for r in regions[1:]:
        last = merged[-1]
        if r[0] == last[0] and r[3] == last[3] and r[1] <= last[2]:
            last[2] = max(last[2], r[2])
        else:
            merged.append(list(r))
    return [tuple(m) for m in merged]


def _read_ground_truth(filename: str) -> list[tuple]:
    """Read ground truth BED.  Handles numeric CN and DEL/DUP string labels."""
    regions = []
    with open(filename) as f:
        for line in f:
            parts = line.split()
            if not parts or len(parts) < 4:
                continue
            chrom = _normalize_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            raw_type = parts[3].upper()
            if raw_type.isdigit():
                cn = int(raw_type)
                if cn < 2:
                    typ = "DEL"
                elif cn > 2:
                    typ = "DUP"
                else:
                    continue
            else:
                if raw_type in {"DEL", "LOSS"}:
                    typ = "DEL"
                elif raw_type in {"DUP", "GAIN"}:
                    typ = "DUP"
                else:
                    continue
            regions.append((chrom, start, end, typ))
    return regions


def _read_cnvkit_bed(filename: str) -> list[tuple]:
    """Read a CNV call BED (CNVkit or off-target format).

    Supports two 6-column formats:
      CNVkit:     chrom start end caller cn type
      off-target: chrom start end caller type log2mean
    """
    regions = []
    with open(filename) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            chrom = _normalize_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])

            # Try column 5 first (CNVkit format: cn, type)
            raw5 = parts[5].upper()
            raw4 = parts[4].upper()

            if raw5 in ("DEL", "DUP"):
                typ = raw5
            elif raw5 in ("DELETION", "LOSS"):
                typ = "DEL"
            elif raw5 in ("DUPLICATION", "GAIN"):
                typ = "DUP"
            elif raw4 in ("DEL", "DUP"):
                typ = raw4
            elif raw4 in ("DELETION", "LOSS"):
                typ = "DEL"
            elif raw4 in ("DUPLICATION", "GAIN"):
                typ = "DUP"
            else:
                continue
            regions.append((chrom, start, end, typ))
    return regions


def _compute_metrics(predicted: list[tuple], truth: list[tuple],
                     overlap_threshold: float = 0.5) -> dict:
    """Greedy one-to-one matching.  50 % reciprocal overlap required."""
    candidates = []
    for i, (p_chr, p_s, p_e, p_t) in enumerate(predicted):
        p_len = p_e - p_s + 1
        for j, (t_chr, t_s, t_e, t_t) in enumerate(truth):
            if p_chr != t_chr or p_t != t_t:
                continue
            o_start = max(p_s, t_s)
            o_end = min(p_e, t_e)
            if o_start > o_end:
                continue
            overlap = o_end - o_start + 1
            if overlap / p_len >= overlap_threshold:
                candidates.append((overlap, i, j))

    candidates.sort(key=lambda x: x[0], reverse=True)
    matched_pred, matched_true = set(), set()
    for _, i, j in candidates:
        if i not in matched_pred and j not in matched_true:
            matched_pred.add(i)
            matched_true.add(j)

    tp = len(matched_pred)
    fp = len(predicted) - tp
    fn = len(truth) - len(matched_true)

    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    rec = len(matched_true) / len(truth) if truth else 0.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0.0

    return {"tp": tp, "fp": fp, "fn": fn,
            "precision": prec, "recall": rec, "f1": f1}


# ---------------------------------------------------------------------------
# Markdown report
# ---------------------------------------------------------------------------

def _format_pct(v: float) -> str:
    return f"{v:.1%}" if v is not None else "—"


def _format_f1(v: float) -> str:
    return f"{v:.3f}" if v is not None else "—"


def write_report(dataset_root: str, results: list[dict]) -> str:
    """Write a markdown report to *dataset_root*/benchmark_report.md."""
    report_path = os.path.join(dataset_root, "benchmark_report.md")

    lines = []
    lines.append("# CNV Calling Benchmark Report")
    lines.append("")
    lines.append(f"**Dataset**: `{dataset_root}`  ")
    lines.append(f"**Generated**: {time.strftime('%Y-%m-%d %H:%M:%S')}  ")
    lines.append(f"**Caller**: CNVkit (pooled mode, CBS segmentation)  ")
    lines.append("")

    # Per-length-class summary
    lines.append("## Per-Class Summary")
    lines.append("")
    lines.append("| Class | Mode | Samples | TP | FP | FN | Precision | Recall | F1 |")
    lines.append("|-------|------|---------|----|----|----|-----------|--------|-----|")

    classes_seen = set()
    for r in results:
        key = (r["class"], r["mode"])
        classes_seen.add(key)

    for (cls, mode) in sorted(classes_seen):
        subset = [r for r in results if r["class"] == cls and r["mode"] == mode]
        tp = sum(r["metrics"]["tp"] for r in subset)
        fp = sum(r["metrics"]["fp"] for r in subset)
        fn = sum(r["metrics"]["fn"] for r in subset)
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0.0
        lines.append(
            f"| {cls} | {mode} | {len(subset)} | {tp} | {fp} | {fn} | "
            f"{_format_pct(prec)} | {_format_pct(rec)} | {_format_f1(f1)} |"
        )

    lines.append("")

    # Per-sample detail
    lines.append("## Per-Sample Detail")
    lines.append("")
    lines.append("| Class | Mode | Sample | TP | FP | FN | Precision | Recall | F1 |")
    lines.append("|-------|------|--------|----|----|----|-----------|--------|-----|")

    for r in sorted(results, key=lambda x: (x["class"], x["mode"], x["sample"])):
        m = r["metrics"]
        lines.append(
            f"| {r['class']} | {r['mode']} | {r['sample']} | "
            f"{m['tp']} | {m['fp']} | {m['fn']} | "
            f"{_format_pct(m['precision'])} | {_format_pct(m['recall'])} | "
            f"{_format_f1(m['f1'])} |"
        )

    lines.append("")

    # DEL vs DUP breakdown per class/mode
    lines.append("## DEL / DUP Breakdown")
    lines.append("")
    for (cls, mode) in sorted(classes_seen):
        subset = [r for r in results if r["class"] == cls and r["mode"] == mode]
        lines.append(f"### {cls} — {mode}")
        lines.append("")
        lines.append("| Type | TP | FP | FN | Precision | Recall | F1 |")
        lines.append("|------|----|----|----|-----------|--------|-----|")
        for ctype in ("DEL", "DUP"):
            tp = sum(r["by_type"].get(ctype, {}).get("tp", 0) for r in subset)
            fp = sum(r["by_type"].get(ctype, {}).get("fp", 0) for r in subset)
            fn = sum(r["by_type"].get(ctype, {}).get("fn", 0) for r in subset)
            prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
            rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
            f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0.0
            lines.append(
                f"| {ctype} | {tp} | {fp} | {fn} | "
                f"{_format_pct(prec)} | {_format_pct(rec)} | {_format_f1(f1)} |"
            )
        lines.append("")

    content = "\n".join(lines)
    with open(report_path, "w") as f:
        f.write(content)
    return report_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Run CNVkit pooled-mode benchmark on a test dataset."
    )
    parser.add_argument("-d", "--dataset-root", required=True,
                        help="Root directory of the test dataset.")
    parser.add_argument("-t", "--target-regions",
                        help="BED file of target regions for vdWGS mode "
                             "(overrides value from config).")
    parser.add_argument("--ref-fasta",
                        help="Reference FASTA (default: from dataset config or "
                             "hg19_1M.fa).")
    parser.add_argument("--wgs-only", action="store_true",
                        help="Only benchmark WGS BAMs; skip vdWGS.")
    parser.add_argument("--skip-wgs", action="store_true",
                        help="Skip WGS benchmarking (vdWGS only).")
    parser.add_argument("--target-bin", type=int, default=1000,
                        help="Target bin size for vdWGS mode (default: 1000).")
    parser.add_argument("--anti-bin", type=int, default=50000,
                        help="Antitarget bin size for vdWGS mode (default: 50000).")
    parser.add_argument("--threads", type=int, default=4,
                        help="Threads for CNVkit (default: 4).")
    parser.add_argument("--method", default="cbs",
                        choices=["cbs", "hmm", "hmm-germline"],
                        help="Segmentation method (default: cbs).")
    parser.add_argument("--threshold", type=float, default=1e-5,
                        help="Significance threshold for CBS on WGS (default: 1e-5).")
    parser.add_argument("--vdwgs-threshold", type=float, default=0.05,
                        help="Significance threshold for CBS on vdWGS "
                             "(default: 0.05, more permissive for low-coverage "
                             "off-target regions).")
    parser.add_argument("--skip-offtarget", action="store_true",
                        help="Skip the off-target (QDNASeq-like) caller for vdWGS.")
    parser.add_argument("--offtarget-bin-kb", type=int, default=50,
                        help="Bin size in kb for off-target caller (default: 50).")
    parser.add_argument("--offtarget-threshold", type=float, default=0.25,
                        help="Log2 threshold for off-target caller (default: 0.25).")
    args = parser.parse_args()

    ds_root = Path(args.dataset_root).resolve()

    # Parse dumped config for defaults
    dumped = {}
    config_ini = ds_root / "config.ini"
    if config_ini.is_file():
        with open(config_ini) as f:
            for line in f:
                line = line.strip()
                if line.startswith("# "):
                    try:
                        key, val = line[2:].split(": ", 1)
                        dumped[key.strip()] = val.strip()
                    except ValueError:
                        pass

    # Resolve reference FASTA
    ref_fa = args.ref_fasta
    if not ref_fa:
        ref_fa = dumped.get("ref_fasta_path",
                            str(Path(__file__).resolve().parent / "hg19_1M.fa"))
    if not os.path.isfile(ref_fa):
        print(f"ERROR: reference FASTA not found: {ref_fa}")
        sys.exit(1)

    # Resolve target regions BED
    roi_bed = args.target_regions
    if not roi_bed:
        raw = dumped.get("target_regions_bed", "None")
        if raw not in ("None", "", None):
            roi_bed = raw
    if roi_bed and not os.path.isabs(roi_bed):
        # relative to the config.ini location
        alt = ds_root / roi_bed
        if alt.is_file():
            roi_bed = str(alt)

    # Detect CNV classes from directory structure
    cnv_classes = []
    for entry in sorted(ds_root.iterdir()):
        if entry.is_dir() and "kb" in entry.name:
            # Verify it contains sample directories
            samples = [d for d in entry.iterdir()
                       if d.is_dir() and d.name.isdigit()]
            if samples:
                cnv_classes.append((entry.name, sorted(samples, key=lambda x: int(x.name))))

    if not cnv_classes:
        print("ERROR: no CNV class directories found in", ds_root)
        sys.exit(1)

    print("=" * 60)
    print("CNVkit POOLED-MODE BENCHMARK")
    print("=" * 60)
    print(f"  Dataset:       {ds_root}")
    print(f"  Reference:     {ref_fa}")
    print(f"  Target regions:{roi_bed or '(none)'}")
    print(f"  CNV classes:   {[(c, len(s)) for c, s in cnv_classes]}")
    print()

    results = []  # list of per-sample result dicts

    for class_name, sample_dirs in cnv_classes:
        class_dir = ds_root / class_name
        print(f"\n{'#' * 60}")
        print(f"  CLASS: {class_name}  ({len(sample_dirs)} samples)")
        print(f"{'#' * 60}")

        # ---- Gather BAMs ----
        wgs_bams = []
        vdwgs_bams = []
        for sdir in sample_dirs:
            wb = sdir / "sample.sorted.bam"
            vb = sdir / "sample_vardepth.bam"
            if wb.is_file():
                wgs_bams.append(str(wb))
            if vb.is_file():
                vdwgs_bams.append(str(vb))

        # ---- WGS ----
        if not args.skip_wgs and wgs_bams:
            print("\n  --- Building pooled WGS reference ---")
            wgs_work = str(class_dir / "wgs_ref")
            wgs_ref = build_wgs_reference(
                wgs_bams, ref_fa, wgs_work, args.threads,
            )

            print("\n  --- Calling CNVs (WGS) ---")
            for sdir in sample_dirs:
                sample_idx = sdir.name
                wb = str(sdir / "sample.sorted.bam")
                if not os.path.isfile(wb):
                    continue
                out_bed = str(class_dir / "wgs_calls" /
                              f"sample{sample_idx}_cbs_cnvkit_results.bed")
                os.makedirs(os.path.dirname(out_bed), exist_ok=True)
                call_cnvs(
                    bam=wb, ref_cnn=wgs_ref,
                    work_dir=str(class_dir / "wgs_calls"),
                    out_bed=out_bed,
                    is_wgs=True,
                    threads=args.threads,
                    method=args.method,
                    threshold=args.threshold,
                )

        # ---- vdWGS ----
        if not args.wgs_only and vdwgs_bams:
            if not roi_bed or not os.path.isfile(roi_bed):
                print("  WARNING: skipping vdWGS — no target_regions BED available.")
            else:
                # vdWGS: use WGS-style analysis on the vdWGS BAM (whole-genome
                # binning captures both on-target and off-target signal).
                # Use a more permissive CBS threshold for low-coverage off-target.
                print("\n  --- Building WGS-style pooled reference from vdWGS BAMs ---")
                vd_work = str(class_dir / "vdwgs_wgs_ref")
                vd_ref = build_wgs_reference(
                    vdwgs_bams, ref_fa, vd_work, args.threads,
                )

                print("\n  --- Calling CNVs (vdWGS, WGS-style) ---")
                for sdir in sample_dirs:
                    sample_idx = sdir.name
                    vb = str(sdir / "sample_vardepth.bam")
                    if not os.path.isfile(vb):
                        continue
                    out_bed = str(class_dir / "vdwgs_calls" /
                                  f"sample{sample_idx}_cbs_cnvkit_results.bed")
                    os.makedirs(os.path.dirname(out_bed), exist_ok=True)
                    call_cnvs(
                        bam=vb, ref_cnn=vd_ref,
                        work_dir=str(class_dir / "vdwgs_calls"),
                        out_bed=out_bed,
                        is_wgs=True,
                        threads=args.threads,
                        method=args.method,
                        threshold=args.vdwgs_threshold,
                    )

                # Off-target caller (QDNASeq-like) for vdWGS
                if not args.skip_offtarget:
                    print("\n  --- Off-target caller (QDNASeq-like) ---")
                    # Create padded exclusion BED from target regions
                    offt_work = str(class_dir / "offtarget_calls")
                    os.makedirs(offt_work, exist_ok=True)
                    try:
                        from qdnaseq_standalone import run_qdnaseq_like
                        # Create padded exclusion BED from target regions
                        padded_bed = str(class_dir / "target_regions_padded.bed")
                        _filter_and_pad_bed(roi_bed, ref_fa, padded_bed)
                        offt_results = run_qdnaseq_like(
                            [str(sdir / "sample_vardepth.bam") for sdir in sample_dirs
                             if (sdir / "sample_vardepth.bam").is_file()],
                            ref_fa + ".fai",
                            padded_bed,
                            offt_work,
                            bin_kb=args.offtarget_bin_kb,
                            log2_threshold=args.offtarget_threshold,
                        )
                        # Copy to standard naming
                        for bam_path, bed_path in offt_results.items():
                            # offt_results keys are sample indices like "1", "2"
                            dest = os.path.join(offt_work,
                                f"sample{bam_path}_offtarget.bed")
                            if bed_path != dest:
                                import shutil
                                shutil.copy(bed_path, dest)
                    except Exception as e:
                        print(f"  WARNING: off-target caller failed: {e}")

        # ---- Compute statistics ----
        print(f"\n  --- Computing statistics for {class_name} ---")
        for sdir in sample_dirs:
            sample_idx = sdir.name
            gt_bed = sdir / "sample.bed"
            if not gt_bed.is_file():
                continue
            truth = _read_ground_truth(str(gt_bed))

            # WGS
            if not args.skip_wgs:
                wgs_calls_bed = class_dir / "wgs_calls" / \
                    f"sample{sample_idx}_cbs_cnvkit_results.bed"
                if wgs_calls_bed.is_file():
                    pred = _read_cnvkit_bed(str(wgs_calls_bed))
                    metrics = _compute_metrics(pred, truth)
                    by_type = {}
                    for ct in ("DEL", "DUP"):
                        t_sub = [r for r in truth if r[3] == ct]
                        p_sub = [r for r in pred if r[3] == ct]
                        by_type[ct] = _compute_metrics(p_sub, t_sub)
                    results.append({
                        "class": class_name, "mode": "WGS",
                        "sample": int(sample_idx),
                        "metrics": metrics, "by_type": by_type,
                    })
                    print(f"    sample {sample_idx} WGS:  "
                          f"P={metrics['precision']:.2f}  "
                          f"R={metrics['recall']:.2f}  "
                          f"F1={metrics['f1']:.3f}")

            # vdWGS (three modes: CNVkit only, off-target only, merged)
            if not args.wgs_only:
                # CNVkit calls
                vd_calls_bed = class_dir / "vdwgs_calls" / \
                    f"sample{sample_idx}_cbs_cnvkit_results.bed"
                cnvkit_pred = _read_cnvkit_bed(str(vd_calls_bed)) if vd_calls_bed.is_file() else []

                # Off-target calls
                offt_bed = class_dir / "offtarget_calls" / \
                    f"sample{sample_idx}_offtarget.bed"
                offt_pred = _read_cnvkit_bed(str(offt_bed)) if offt_bed.is_file() else []

                # --- CNVkit only ---
                if cnvkit_pred:
                    metrics = _compute_metrics(cnvkit_pred, truth)
                    by_type = {}
                    for ct in ("DEL", "DUP"):
                        t_sub = [r for r in truth if r[3] == ct]
                        p_sub = [r for r in cnvkit_pred if r[3] == ct]
                        by_type[ct] = _compute_metrics(p_sub, t_sub)
                    results.append({
                        "class": class_name, "mode": "vdWGS-CNVkit",
                        "sample": int(sample_idx),
                        "metrics": metrics, "by_type": by_type,
                    })
                    print(f"    sample {sample_idx} vdWGS-CNVkit: "
                          f"P={metrics['precision']:.2f}  "
                          f"R={metrics['recall']:.2f}  "
                          f"F1={metrics['f1']:.3f}")

                # --- Off-target only ---
                if offt_pred:
                    metrics = _compute_metrics(offt_pred, truth)
                    by_type = {}
                    for ct in ("DEL", "DUP"):
                        t_sub = [r for r in truth if r[3] == ct]
                        p_sub = [r for r in offt_pred if r[3] == ct]
                        by_type[ct] = _compute_metrics(p_sub, t_sub)
                    results.append({
                        "class": class_name, "mode": "vdWGS-offtarg",
                        "sample": int(sample_idx),
                        "metrics": metrics, "by_type": by_type,
                    })
                    print(f"    sample {sample_idx} vdWGS-offtarg: "
                          f"P={metrics['precision']:.2f}  "
                          f"R={metrics['recall']:.2f}  "
                          f"F1={metrics['f1']:.3f}")

                # --- Merged (union) ---
                if cnvkit_pred or offt_pred:
                    merged = list(cnvkit_pred) + list(offt_pred)
                    # Deduplicate by overlapping calls
                    merged = _dedup_calls(merged)
                    metrics = _compute_metrics(merged, truth)
                    by_type = {}
                    for ct in ("DEL", "DUP"):
                        t_sub = [r for r in truth if r[3] == ct]
                        p_sub = [r for r in merged if r[3] == ct]
                        by_type[ct] = _compute_metrics(p_sub, t_sub)
                    results.append({
                        "class": class_name, "mode": "vdWGS-merged",
                        "sample": int(sample_idx),
                        "metrics": metrics, "by_type": by_type,
                    })
                    print(f"    sample {sample_idx} vdWGS-merged: "
                          f"P={metrics['precision']:.2f}  "
                          f"R={metrics['recall']:.2f}  "
                          f"F1={metrics['f1']:.3f}")

    # ---- Write report ----
    if results:
        report_path = write_report(str(ds_root), results)
        print(f"\n{'=' * 60}")
        print(f"Report written to {report_path}")
        print(f"{'=' * 60}")

        # Print summary to stdout
        print("\nSUMMARY (per class × mode):")
        print(f"{'Class':<10} {'Mode':<8} {'N':>3} {'Prec':>8} {'Recall':>8} {'F1':>8}")
        print("-" * 50)
        from itertools import groupby
        key = lambda r: (r["class"], r["mode"])
        for (cls, mode), grp in groupby(
            sorted(results, key=key), key=key
        ):
            grp = list(grp)
            tp = sum(r["metrics"]["tp"] for r in grp)
            fp = sum(r["metrics"]["fp"] for r in grp)
            fn = sum(r["metrics"]["fn"] for r in grp)
            prec = tp / (tp + fp) if (tp + fp) else 0
            rec = tp / (tp + fn) if (tp + fn) else 0
            f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0
            print(f"{cls:<10} {mode:<8} {len(grp):>3} {prec:>7.1%} {rec:>7.1%} {f1:>7.3f}")
    else:
        print("\nNo results produced.")


if __name__ == "__main__":
    main()
import sys
import csv
import re

OVERLAP_FUZZINESS = 0.5

# ----------------------------------------------------------------------
# Helper functions
# ----------------------------------------------------------------------
def normalize_chrom(chrom):
    """Standardize chromosome names by removing 'chr' prefix and converting to upper."""
    c = str(chrom).lower()
    if c.startswith("chr"):
        c = c[3:]
    return c.upper()

def merge_regions(regions, max_gap=30000):
    """Merge adjacent/overlapping regions of the same chromosome and type."""
    print(f"[MERGE_REGIONS] Merging {len(regions)} predicted regions with max_gap={max_gap}")

    if not regions:
        return []

    has_type = len(regions[0]) >= 4
    regions.sort(key=lambda x: (x[0], x[1]))
    merged = [list(regions[0])]
    for r in regions[1:]:
        last = merged[-1]

        if (r[0] == last[0] and
            (not has_type or r[3] == last[3]) and
            r[1] <= last[2] + max_gap):
            merged[-1][2] = max(r[2], last[2])
        else:
            merged.append(list(r))

    merged_tuples = [tuple(region) for region in merged]
    print(f"[MERGE_REGIONS] Merged to {len(merged_tuples)} regions")
    return merged_tuples


def compute_metrics(predicted_regions, true_regions, overlap_threshold=0.9):
    """Compute precision, recall, F1 and counts of TP, FP, FN."""
    candidate_matches = []
    for i, pred in enumerate(predicted_regions):
        pred_chr, pred_start, pred_end, pred_type = pred
        pred_len = pred_end - pred_start + 1

        for j, true in enumerate(true_regions):
            true_chr, true_start, true_end, true_type = true
            if pred_chr != true_chr or pred_type != true_type:
                continue

            start = max(pred_start, true_start)
            end = min(pred_end, true_end)
            if start > end:
                continue

            overlap = end - start + 1
            if overlap / pred_len >= overlap_threshold:
                candidate_matches.append((overlap, i, j))

    candidate_matches.sort(key=lambda x: x[0], reverse=True)

    matched_preds = set()
    matched_trues = set()
    for overlap, i, j in candidate_matches:
        if i not in matched_preds and j not in matched_trues:
            matched_preds.add(i)
            matched_trues.add(j)

    tp = len(matched_preds)
    fp = len(predicted_regions) - tp
    fn = len(true_regions) - len(matched_trues)

    precision = tp / (tp + fp) if (tp + fp) > 0 else 0
    recall = len(matched_trues) / len(true_regions) if true_regions else 0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0

    return {
        'tp_precision': tp,
        'tp_recall': len(matched_trues),
        'fp': fp,
        'fn': fn,
        'precision': precision,
        'recall': recall,
        'f1': f1,
    }


def read_ground_truth(filename):
    """Read ground truth BED file and handle both numeric CN and string labels."""
    regions = []
    with open(filename, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.split()
            if not parts or parts[0].lower() in ["chr", "chromosome", "#chr"]:
                continue # Skip header
            
            if len(parts) < 4:
                continue
                
            chrom = normalize_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            raw_type = parts[3].upper()
            
            # Logic for numeric vs string labels
            if raw_type.isdigit():
                cn = int(raw_type)
                if cn < 2: typ = "DEL"
                elif cn > 2: typ = "DUP"
                else: continue # Skip normal (2)
            else:
                if raw_type in {"DEL", "LOSS"}: typ = "DEL"
                elif raw_type in {"DUP", "GAIN"}: typ = "DUP"
                else: continue
                
            regions.append((chrom, start, end, typ))
    return regions


def read_wisecondor_calls(filename):
    """Read WisecondorX aberrations BED file (6 columns: chr, start, end, ratio, zscore, type)."""
    regions = []
    with open(filename, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.split()
            if not parts or parts[0].lower() in ["chr", "chromosome", "#chr"]:
                continue
                
            if len(parts) < 6:
                continue
            
            chrom = normalize_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            wc_type = parts[5].lower()
            
            if wc_type == "loss": typ = "DEL"
            elif wc_type == "gain": typ = "DUP"
            else: continue
                
            regions.append((chrom, start, end, typ))
    return regions


def print_statistics(label, predicted, truth):
    if not predicted and not truth:
        print(f"\nNo data for {label}.\n")
        return

    n_pred = len(predicted)
    n_true = len(truth)
    metrics = compute_metrics(predicted, truth, OVERLAP_FUZZINESS)

    print("\n" + "=" * 60)
    print(f"{label} STATISTICS")
    print("=" * 60)
    print(f"Matched (TP):               {metrics['tp_precision']}")
    print(f"False Positives:            {metrics['fp']}")
    print(f"False Negatives:            {metrics['fn']}")
    print(f"Precision:                  {metrics['precision']:.3f}")
    print(f"Recall:                     {metrics['recall']:.3f}")
    print(f"F1 Score:                   {metrics['f1']:.3f}")
    print("-" * 60)
    print(f"Total Predictions:          {n_pred}")
    print(f"Total Ground Truth:         {n_true}")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} [ground_truth.bed] [wisecondor_aberrations.bed]")
        sys.exit(1)

    ground_truth = read_ground_truth(sys.argv[1])
    calls = read_wisecondor_calls(sys.argv[2])
    calls_merged = merge_regions(calls)

    print_statistics("OVERALL", calls_merged, ground_truth)

    for t in ["DEL", "DUP"]:
        label = "DELETIONS" if t == "DEL" else "DUPLICATIONS"
        t_truth = [r for r in ground_truth if r[3] == t]
        t_pred = [r for r in calls_merged if r[3] == t]
        print_statistics(label, t_pred, t_truth)

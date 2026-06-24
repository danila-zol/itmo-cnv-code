#!/bin/bash
set -e

# ================= CONFIGURATION =================
INPUT_BAM="wisecondor_test.sorted.bam"
ROI_BED="target_regions.bed" # Your targets (CNVs) to KEEP at full depth
OUTPUT_BAM="test_test_vardepth.bam"

# Downsampling Factor for Background
DOWNSAMPLE_FACTOR="42.10" # This keeps 10% of background (approx 1x if original was 10x)

# ================= EXECUTION =================

echo "Starting Variable Depth Simulation..."
echo "  Input BAM: $INPUT_BAM"
echo "  ROI List:  $ROI_BED"
echo "  Factor:    $DOWNSAMPLE_FACTOR"

# 1. Split the BAM
# -L: Select reads overlapping the BED file
# -b: Output BAM format
# -U: Write reads NOT selected (background) to this specific file
# > : Standard output receives the SELECTED reads (ROIs)

echo "Step 1: Splitting BAM into ROIs and Background..."
samtools view -b -L "$ROI_BED" -U background_full.bam "$INPUT_BAM" > roi_full.bam

# 2. Downsample the Background
echo "Step 2: Downsampling background..."
samtools view -b -s "$DOWNSAMPLE_FACTOR" background_full.bam > background_downsampled.bam

# 3. Merge Files
echo "Step 3: Merging ROIs with downsampled background..."
samtools merge -c -f "$OUTPUT_BAM" roi_full.bam background_downsampled.bam

# 4. Cleanup & Index
echo "Step 4: Cleanup and Indexing..."
rm roi_full.bam background_full.bam background_downsampled.bam
samtools index "$OUTPUT_BAM"

echo "------------------------------------------------"
echo "Success!"
echo "Created: $OUTPUT_BAM"
echo "------------------------------------------------"

# Verification
echo "Quick Read Count Check:"
echo "Original: $(samtools view -c $INPUT_BAM)"
echo "Variable: $(samtools view -c $OUTPUT_BAM)"

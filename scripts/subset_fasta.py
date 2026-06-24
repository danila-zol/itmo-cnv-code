#!/usr/bin/env python3
import argparse
import sys
import pysam
import re

def print_wrapped_fasta(header, sequence, width=50):
    """
    Prints a FASTA entry with the sequence wrapped to a specific width.
    """
    print(f">{header}")
    for i in range(0, len(sequence), width):
        print(sequence[i : i + width])

def is_standard_chromosome(name):
    """
    Checks if a chromosome name matches standard naming conventions 
    (chr1-22, X, Y, M or just 1-22, X, Y, MT).
    Excludes names with underscores, periods, or extra descriptors.
    """
    # Pattern matches 'chr' followed by 1-22, X, Y, M or just 1-22, X, Y, MT
    # Case insensitive to be safe
    pattern = r'^(chr)?([1-9]|1[0-9]|2[0-2]|[XYM]|MT)$'
    return bool(re.match(pattern, name, re.IGNORECASE))

def extract_accessible_subsets(fasta_path, n, standard_only=False):
    """
    Scans a FASTA file for the first continuous non-N region of at least length n
    for every chromosome/contig and prints the first n bases of that region.
    """
    try:
        # Open the FASTA file using pysam
        with pysam.FastaFile(fasta_path) as fa:
            for contig in fa.references:
                # Skip non-standard chromosomes if the flag is set
                if standard_only and not is_standard_chromosome(contig):
                    continue

                # Fetch the full sequence for the contig
                seq = fa.fetch(contig)
                
                # Use regex to find all continuous sequences of non-N characters
                found = False
                for match in re.finditer(r'[^nN]+', seq):
                    start, end = match.span()
                    region_len = end - start
                    
                    if region_len >= n:
                        # Extract exactly n bases from the start of this valid region
                        subset_seq = seq[start : start + n]
                        
                        # Output in FASTA format with 50bp wrapping
                        print_wrapped_fasta(contig, subset_seq, width=50)
                        
                        found = True
                        break # Move to the next chromosome after finding the first valid region
                
                if not found:
                    print(f"Warning: No continuous non-N region of length {n} found in {contig}", file=sys.stderr)

    except IOError as e:
        print(f"Error opening or reading file: {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"An unexpected error occurred: {e}", file=sys.stderr)
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description="Extract the first continuous non-N region of length n from each chromosome in a FASTA file."
    )
    parser.add_argument(
        "fasta", 
        help="Path to the input FASTA file"
    )
    parser.add_argument(
        "-n", 
        type=int, 
        default=1000000,
        help="Number of base pairs to extract (default: 1,000,000)"
    )
    parser.add_argument(
        "--standard-only",
        action="store_true",
        help="Only include standard chromosomes (chr1-22, X, Y, M) and skip random/scaffold sequences"
    )

    args = parser.parse_args()

    if args.n <= 0:
        print("Error: Length n must be a positive integer.", file=sys.stderr)
        sys.exit(1)

    extract_accessible_subsets(args.fasta, args.n, standard_only=args.standard_only)

if __name__ == "__main__":
    main()

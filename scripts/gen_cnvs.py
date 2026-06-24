import argparse
import os
import pysam
import numpy as np
from collections import deque
import itertools
import subprocess
import time

class CnvGenerator:
    DEFAULT_CNV_TYPES = (0,1,3,4,5)

    def __init__(self,
                 ref_fasta_path: str,
                 variants_matrix: list[tuple[int]], # variants_matrix = [(LEN_IN_BP, COUNT), ...]
                 chrom: None|list[str] = None,
                 blacklist_bed: None|str = None,
                 whitelist_bed: None|str = None,
                 *,
                 pvals: None|list[int] = None,
                 rng_state: None|int = None,
                 cn_dist: None|list[int] = None,
                 cn_types: None|list[int] = None,
                 no_cnv: bool) -> None:
        self.ref_fasta_path = ref_fasta_path
        self.ref_fasta_obj = pysam.FastaFile(self.ref_fasta_path)
        self.variants_matrix = np.array(variants_matrix)
        self.no_cnv = no_cnv
        self.chrom = chrom if chrom is not None else self.ref_fasta_obj.references

        if (pvals is not None):
            self.chrom_pvals = pvals
        else:
            # Generate uniform pvalues if none are provided
            fasta = self.ref_fasta_obj
            chrom_lengths = [l[1] for l in zip(fasta.references, fasta.lengths) if l[0] in self.chrom]
            genome_length = sum(chrom_lengths)
            self.chrom_pvals = [chrom_len/genome_length for chrom_len in chrom_lengths]

        # For invalid pvalues - fail
        assert len(self.chrom_pvals) == len(self.chrom)
        assert 0.99999 < sum(self.chrom_pvals) < 1.00001

        self.cn_types = cn_types if cn_types is not None else CnvGenerator.DEFAULT_CNV_TYPES
        self.cn_dist = cn_dist

        assert len(cn_dist) == len(cn_types) if cn_dist else True

        self.blacklist_bed = blacklist_bed
        self.whitelist_bed = whitelist_bed
        self.mutated_ref0_path = None
        self.mutated_ref1_path = None
        self.reads0_path = None
        self.reads1_path = None
        self.reads_unified1_path = None
        self.reads_unified2_path = None
        self.bam_path = None
        self.variants = {} # dictionary with CNVs per chromosome

        seed_seq = np.random.SeedSequence(rng_state)
        self.rng_seed = seed_seq.entropy
        self.rng = np.random.default_rng(seed_seq)

        self.to_clean = []


    def _find_accessible_regions(self, sequence):
        """Scans a chromosome sequence and returns a deque of accessible (non-'N') regions."""
        freelist = deque()
        in_accessible_region = False
        region_start = 0
        chrom_len = len(sequence)

        for i, base in enumerate(sequence):
            is_n = (base == 'N')
            if is_n and in_accessible_region:
                in_accessible_region = False
                freelist.append((region_start + 1, i - region_start))  # Use 1-based coordinates
            elif not is_n and not in_accessible_region:
                in_accessible_region = True
                region_start = i

        if in_accessible_region:
            freelist.append((region_start + 1, chrom_len - region_start))

        return freelist


    def _read_and_merge_regions_genome(self, bed_file):
        """Reads a BED file and returns a dictionary of merged regions for the entire genome."""
        regions = {}
        with open(bed_file) as f:
            regions = dict.fromkeys(l.strip().split('\t')[0] for l in f)

        for chrom in regions.keys():
            regions[chrom] = self._read_and_merge_regions(bed_file, chrom)

        return regions


    def _read_and_merge_regions(self, bed_file, chrom):
        """Reads a BED file and returns a sorted list of merged regions for the given chromosome."""
        raw_regions = []
        with open(bed_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split()
                if parts[0] == chrom:
                    # BED: 0-based inclusive start, 0-based exclusive end
                    # Convert to 1-based inclusive start, 1-based exclusive end for internal logic
                    start = int(parts[1]) + 1
                    end = int(parts[2]) + 1
                    raw_regions.append((start, end))

        raw_regions.sort()

        if not raw_regions:
            return []

        merged = []
        current_start, current_end = raw_regions[0]

        for next_start, next_end in raw_regions[1:]:
            if next_start <= current_end:
                current_end = max(current_end, next_end)
            else:
                merged.append((current_start, current_end))
                current_start, current_end = next_start, next_end
        merged.append((current_start, current_end))

        return merged


    def _apply_whitelist(self, freelist, whitelist_regions):
        """
        Intersects the freelist with whitelist regions.
        Only keeps segments that fall within the whitelist.
        """
        if not whitelist_regions:
            return freelist

        intersection_freelist = deque()
        whitelist_idx = 0

        for free_start, free_len in freelist:
            free_end = free_start + free_len

            # Advance whitelist index to the first relevant region
            while whitelist_idx < len(whitelist_regions) and whitelist_regions[whitelist_idx][1] <= free_start:
                whitelist_idx += 1

            for i in range(whitelist_idx, len(whitelist_regions)):
                white_start, white_end = whitelist_regions[i]

                if white_start >= free_end:
                    break

                # Find the overlapping range
                overlap_start = max(free_start, white_start)
                overlap_end = min(free_end, white_end)

                if overlap_end > overlap_start:
                    intersection_freelist.append((overlap_start, overlap_end - overlap_start))

        return intersection_freelist


    def _apply_blacklist(self, freelist, blacklist_regions):
        """Subtracts blacklist regions from a freelist, returning a new processed freelist."""
        if not blacklist_regions:
            return freelist

        processed_freelist = deque()
        blacklist_idx = 0

        for free_start, free_len in freelist:
            current_pos = free_start
            free_end_exclusive = free_start + free_len

            # Advance blacklist index to the first relevant region
            while blacklist_idx < len(blacklist_regions) and blacklist_regions[blacklist_idx][1] <= current_pos:
                blacklist_idx += 1

            for i in range(blacklist_idx, len(blacklist_regions)):
                black_start, black_end = blacklist_regions[i]

                if black_start >= free_end_exclusive:
                    break

                if black_start > current_pos:
                    processed_freelist.append((current_pos, black_start - current_pos))

                current_pos = max(current_pos, black_end)

            if current_pos < free_end_exclusive:
                processed_freelist.append((current_pos, free_end_exclusive - current_pos))

        return processed_freelist


    def _place_cnvs_in_freelist(self, freelist, num_variants, length_bp, chrom, variants, variants_dist):
        """Places CNVs in the final freelist and returns a list of generated variants."""
        generated_variants = []
        for _ in range(num_variants):
            usable_lengths = [max(0, length - length_bp) for _, length in freelist]
            total_usable_space = sum(usable_lengths)

            if total_usable_space <= 0:
                print(f"Warning: Not enough space to place more CNVs. Generated {len(generated_variants)} out of {num_variants}.")
                break

            random_offset = self.rng.integers(0, total_usable_space - 1)

            current_usable_offset = 0
            found_node_index = -1
            node_to_split = None

            for i, (start, length) in enumerate(freelist):
                usable_length = max(0, length - length_bp)
                if current_usable_offset + usable_length > random_offset:
                    found_node_index = i
                    node_to_split = (start, length)
                    break
                current_usable_offset += usable_length

            if node_to_split is None:
                print("Error: Could not find a suitable free region. This is a bug.")
                continue

            node_start, node_length = node_to_split
            cnv_start_in_node = random_offset - current_usable_offset
            cnv_start = node_start + cnv_start_in_node
            cnv_end = cnv_start + length_bp
            generated_variants.append((chrom, cnv_start, cnv_end, self.rng.choice(variants, p=self.cn_dist)))

            del freelist[found_node_index]

            # Create new blocks from the split node
            new_blocks = []
            if cnv_start - node_start >= length_bp:
                new_blocks.append((node_start, cnv_start - node_start))

            after_block_start = cnv_end
            after_block_len = (node_start + node_length) - after_block_start
            if after_block_len >= length_bp:
                new_blocks.append((after_block_start, after_block_len))

            for block in reversed(new_blocks):
                freelist.insert(found_node_index, block)

        return generated_variants


    def generate_mutated_reference(self, output0, output1):
        if self.no_cnv:
            print("No CNVs, skipping mutated reference generation")
            self.mutated_ref0_path = self.ref_fasta_path
            self.mutated_ref1_path = self.ref_fasta_path
            return

        self.mutated_ref0_path = output0
        self.mutated_ref1_path = output1

        def _write_chrom(fd, chrom, seq, width=80):
            fd.write(f">{chrom}\n")
            for i in range(0, len(seq), width):
                fd.write(seq[i:i+width] + "\n")

        with open(self.mutated_ref0_path, 'w', encoding='ascii') as output_fd0, \
            open(self.mutated_ref1_path, 'w', encoding='ascii') as output_fd1:
            for chrom, variants in self.variants.items():
                seq0 = self._mutate_reference_chrom(chrom, variants, skip_odd=False)
                seq1 = self._mutate_reference_chrom(chrom, variants, skip_odd=True)

                _write_chrom(output_fd0, chrom, seq0)
                _write_chrom(output_fd1, chrom, seq1)

            # Copy chromosomes without any CNVs verbatim
            for chrom in self.ref_fasta_obj.references:
                if not chrom in self.variants.keys():
                    _write_chrom(output_fd0, chrom, self.ref_fasta_obj.fetch(chrom))
                    _write_chrom(output_fd1, chrom, self.ref_fasta_obj.fetch(chrom))


    def generate_reads(self, output, read_depth):
        # art_illumina -ss HS25 -na -i test_cnvs.mutated.fa -p -l 150 -f 10 -s 10 -m 200 -o simulated_10x_base
        self.reads0_path = os.path.splitext(self.mutated_ref0_path)[0] + "_readshap0"
        self.reads1_path = os.path.splitext(self.mutated_ref1_path)[0] + "_readshap1"
        subprocess.run([
            "art_illumina",
            "-rs", str(self.rng.integers(2000000)),
            "-ss", "HS25",
            "-na",
            "-i", self.mutated_ref0_path,
            "-p",
            "-l", "150",
            "-f", str(read_depth/2),
            "-s", "10",
            "-m", "350",
            "-o", self.reads0_path
        ], check=True)

        subprocess.run([
            "art_illumina",
            "-rs", str(self.rng.integers(2000000)),
            "-ss", "HS25",
            "-na",
            "-i", self.mutated_ref1_path,
            "-p",
            "-l", "150",
            "-f", str(read_depth/2),
            "-s", "10",
            "-m", "350",
            "-o", self.reads1_path
        ], check=True)

        self.reads_unified1_path = output + "1.fq"
        self.reads_unified2_path = output + "2.fq"
        self._merge_with_suffix(f"{self.reads0_path}1.fq", f"{self.reads1_path}1.fq",
                           self.reads_unified1_path, "_hap0", "_hap1")
        self._merge_with_suffix(f"{self.reads0_path}2.fq", f"{self.reads1_path}2.fq",
                           self.reads_unified2_path, "_hap0", "_hap1")


    def _merge_with_suffix(self, in1_path: str, in2_path: str, out_path: str, suf1: str, suf2: str) -> None:
        """
        Merge two FASTQ files, adding a haplotype-specific suffix to read names
        before the /1 or /2 to keep pairing information intact and names unique.
        """
        suffixes = {in1_path: suf1, in2_path: suf2}

        with open(out_path, "w") as fout:
            for input_path in [in1_path, in2_path]:
                suffix = suffixes[input_path]

                with open(input_path) as fin:
                    for line in fin:
                        line = line.rstrip("\n")

                        if not line.startswith("@"):
                            fout.write(line + "\n")
                            continue

                        if "/1" in line:
                            new_line = line.replace("/1", suffix + "/1", 1)
                        elif "/2" in line:
                            new_line = line.replace("/2", suffix + "/2", 1)
                        else:
                            # for single-end or malformed names, just append
                            new_line = line + suffix

                        fout.write(new_line + "\n")


    def _generate_sam(self, output):
        with open(output, 'w') as f:
            subprocess.run([
                "bwa", "mem",
                "-t", "4",
                self.ref_fasta_path,
                f"{self.reads_unified1_path}",
                f"{self.reads_unified2_path}"
            ], stdout=f, check=True)

    def generate_and_process_bam(self, output):
        sam = output + ".sam"
        bam = output + ".bam"
        bam_sorted = output + ".sorted.bam"
        self._generate_sam(sam)

        subprocess.run([
            "samtools", "view",
            "-@", "4",
            "-bS", sam,
            "-o", bam
        ], check=True)

        subprocess.run([
            "samtools", "sort",
            "-@", "4",
            bam,
            "-o", bam_sorted,
        ], check=True)

        subprocess.run([
            "samtools", "index",
            "-@", "4",
            bam_sorted
        ], check=True)

        self.to_clean.extend([sam, bam])


    def _mutate_reference_chrom(self, chrom, variants, skip_odd=False):
        """Creates a mutated reference FASTA by applying CNVs to the sequence."""
        print(f"Generating mutated reference for {chrom}...")
        fasta = pysam.FastaFile(self.ref_fasta_path)
        full_seq = fasta.fetch(chrom).upper()

        sorted_vars = sorted(variants, key=lambda x: x[1])

        mutated_parts = []
        last_pos = 0

        for v_chrom, start, end, v_type in sorted_vars:
            assert v_chrom == chrom
            start_idx = start - 1
            end_idx = end - 1

            mutated_parts.append(full_seq[last_pos:start_idx])
            cnv_seq = full_seq[start_idx:end_idx]


            v_type -= (v_type % 2) * skip_odd
            v_type += (v_type % 2) * (not skip_odd)
            if v_type == 0:
                pass
            else:
                mutated_parts.append(cnv_seq * (v_type // 2))

            last_pos = end_idx

        mutated_parts.append(full_seq[last_pos:])
        mutated_seq = "".join(mutated_parts)

        return mutated_seq


    # TODO(DZ) Do not reread the whitelist and blacklist
    def _generate_cnvs_chrom(self, num_variants, lengths_bp, chrom, blacklist_bed=None, whitelist_bed=None):
        """Generates non-overlapping CNVs for one chromosome"""
        fasta = pysam.FastaFile(self.ref_fasta_path)
        chrom_len = fasta.get_reference_length(chrom)

        print(f"Scanning {chrom} for accessible regions...")
        sequence = fasta.fetch(chrom, 0, chrom_len).upper()
        freelist = self._find_accessible_regions(sequence)
        print(f"Found {len(freelist)} initial accessible regions.")

        if whitelist_bed:
            print(f"Applying whitelist from {whitelist_bed}...")
            whitelist_regions = self._read_and_merge_regions(whitelist_bed, chrom)
            freelist = self._apply_whitelist(freelist, whitelist_regions)
            print(f"Freelist contains {len(freelist)} regions after whitelisting.")

        if blacklist_bed:
            print(f"Applying blacklist from {blacklist_bed}...")
            blacklist_regions = self._read_and_merge_regions(blacklist_bed, chrom)
            freelist = self._apply_blacklist(freelist, blacklist_regions)
            print(f"Freelist contains {len(freelist)} regions after blacklisting.")

        freelist = deque([(start, length) for start, length in freelist if length >= min(lengths_bp)])
        print(f"Found {len(freelist)} regions large enough for {min(lengths_bp)/1000}kb CNVs.")

        variants = []
        for n, length_bp in zip(num_variants, lengths_bp):
            variants.extend(self._place_cnvs_in_freelist(freelist, n, length_bp, chrom, self.cn_types, self.cn_dist))

        return variants


    def generate_cnvs(self):
        if self.no_cnv:
          print("No CNVs, skipping generation")
          return

        counts, lengths = self.variants_matrix[:, 1], self.variants_matrix[:, 0]

        # If working with just one chromosome, run on it and short curcuit
        if len(self.chrom) == 1:
            chrom_name = self.chrom[0]
            self.variants[chrom_name] = self._generate_cnvs_chrom(
                counts, lengths, chrom_name, self.blacklist_bed, self.whitelist_bed)
            return

        fasta = self.ref_fasta_obj
        # each column is a chromosome, each row is the number of CNVs for length
        cnvs = self.rng.multinomial(counts, self.chrom_pvals)

        for chrom, n in zip(self.chrom, cnvs.T):
            # n is the vector of counts per length type per chromosome, lengths is the vector of lengths.
            # looks good.
            self.variants[chrom] = self._generate_cnvs_chrom(n, lengths, chrom, self.blacklist_bed, self.whitelist_bed)


    def dump_cnv_file(self, path: str):
        with open(path, 'w', encoding='ascii') as f:
            for v in itertools.chain.from_iterable(self.variants.values()):
                f.write(f"{v[0]}\t{v[1]-1}\t{v[2]-1}\t{v[3]}\n")


    def cleanup(self):
        """
        Remove all intermediate files generated by the CNV simulation pipeline,
        preserving only:
          - Mutated reference FASTA files (if generated)
          - Final sorted BAM and its index
          - CNV BED file
        """
        to_delete = []

        # Original ART output FASTQ files (two per haplotype)
        if self.reads0_path:
            to_delete.extend([f"{self.reads0_path}1.fq", f"{self.reads0_path}2.fq"])
        if self.reads1_path:
            to_delete.extend([f"{self.reads1_path}1.fq", f"{self.reads1_path}2.fq"])

        # Unified FASTQ files (interleaved haplotypes)
        if self.reads_unified1_path:
            to_delete.append(self.reads_unified1_path)
        if self.reads_unified2_path:
            to_delete.append(self.reads_unified2_path)

        # SAM and unsorted BAM files
        to_delete.extend(self.to_clean)

        # Remove each file if it exists
        for fpath in to_delete:
            if fpath and os.path.exists(fpath):
                os.remove(fpath)

def _kbp2bp(i):
    """kilobases to bases"""
    return i * 1000

def _parse_numeric_list(s: None|str, conversion: callable, sep = ",") -> None|list:
    return list(map(conversion, s.split(sep))) if s else s

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate valid CNV locations and optionally a mutated reference.")
    parser.add_argument("-f", "--fasta", required=True, help="Path to reference FASTA file")
    parser.add_argument("-n", "--number", type=str, default="10", help="List of CNV numbers (100[,50,10,...])")
    parser.add_argument("-l", "--length", type=str, default="100", help="List of lengths in KB (100[,200,300,...])")
    parser.add_argument("-o", "--output", default="cnv_variants", help="Output prefix")
    parser.add_argument("--chrom", type=str, default="", help="One or a list of chromosomes to generate CNVs on")
    parser.add_argument("--whitelist-bed", type=str, help="Path to a BED file with regions where CNVs CAN be placed.")
    parser.add_argument("--blacklist-bed", type=str, help="Path to a BED file with regions to exclude.")
    parser.add_argument("-m", "--mutate-ref", action="store_true", help="Output a mutated reference FASTA file.")
    parser.add_argument("--no-cnv", action="store_true")
    parser.add_argument("--cn-dist", type=str)
    parser.add_argument("--cn-types", type=str)
    parser.add_argument("--chrom-pvals", type=str)
    parser.add_argument("--read-depth", type=float, default=10.0)

    args = parser.parse_args()

    # Create output directory (and parents) if it doesn't exist
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    variants = np.array([
        _parse_numeric_list(args.length, lambda x: _kbp2bp(int(x))),
        _parse_numeric_list(args.number, int)
    ]).T if not args.no_cnv else np.zeros((1,2), dtype=int)

    cn_dist  = _parse_numeric_list(args.cn_dist, float)
    cn_types = _parse_numeric_list(args.cn_types, int)
    pvals    = _parse_numeric_list(args.chrom_pvals, float)

    chromosomes = args.chrom.split(",") if args.chrom else None

    cnv_generator = CnvGenerator(args.fasta, variants, chromosomes, args.blacklist_bed, args.whitelist_bed, cn_types = cn_types, cn_dist = cn_dist, pvals = pvals, no_cnv = args.no_cnv)
    cnv_generator.generate_cnvs()
    cnv_generator.dump_cnv_file(args.output + ".bed")
    if args.mutate_ref:
        cnv_generator.generate_mutated_reference(args.output + "0.fa", args.output + "1.fa")
        cnv_generator.generate_reads(args.output, args.read_depth)
        cnv_generator.generate_and_process_bam(args.output)
        cnv_generator.cleanup()

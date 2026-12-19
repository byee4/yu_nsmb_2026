#!/usr/bin/env python3
"""
Script to read a FASTA.gz file, add sequence lengths to headers, and save to a new FASTA.gz file.
Uses BioPython SeqIO for robust FASTA handling.
"""
import argparse
import pandas as pd
import numpy as np
import os
import glob
import pybedtools
import pyBigWig
import pysam
from pyfaidx import Fasta
from Bio.Seq import Seq
import math

class Density:
    def values(self, chrom, start, end, strand):
        return 0

class ReadDensity(Density):
    """
    ReadDensity class
    Attributes:
        self.pos(positive *.bw file)
        self.neg(negative *.bw file)
    """

    def __init__(self, pos, neg, name=None, bam=None):
        try:
            self.pos = pyBigWig.open(pos)
            self.neg = pyBigWig.open(neg)
            self.name = name if name is not None else pos.replace(
                'pos', '*'
            ).replace(
                'neg', '*'
            )
        except Exception as e:
            print("couldn't open the bigwig files!")
            print(e)

    def values(self, chrom, start, end, strand):
        """

        Parameters
        ----------
        chrom : basestring
            (eg. chr1)
        start : int
            0-based start (first position in chromosome is 0)
        end : int
            1-based end (last position is not included)
        strand : str
            either '+' or '-'

        Returns
        -------
        densites : list
            values corresponding to density over specified positions.
        """

        try:
            if strand == "+":
                return self.pos.values(chrom, start, end)
            elif strand == "-":
                return list(reversed(self.neg.values(chrom, start, end)))
            else:
                print("Strand neither + or -")
                return 1
        except RuntimeError:
            # usually occurs when no chromosome exists in the bigwig file
            return [np.NaN] * abs(start - end)
            
def coords_from_circ(circ_string):
    """Convert circ_string into a single BED interval.

    circ_string is chromosome:start|end with a 1-based inclusive start/end.
    Subtract one from start and retain end to produce a zero-based half-open
    pybedtools.BedTool. Invalid delimiters or coordinates raise parsing errors.
    """
    chrom, position = circ_string.split(':')
    start, end = position.split('|')
    
    return pybedtools.BedTool([pybedtools.create_interval_from_list(
        [chrom, str(int(start)-1), end]
    )])

def parse_eclip_sites(f, log2fold, region=None):
    windows = pd.read_csv(f, compression='gzip', sep='\t')
    windows = windows[windows['enrichment_l2or_mean']>=log2fold]
    print(f"{windows.shape[0]} windows enriched above log2 {log2fold} fold (mean)")
    if region is not None:
        windows = windows[windows['feature_type_top']==region]
        print(f"{windows.shape[0]} windows enriched above log2 {log2fold} fold (mean) and in {region} region")
    binding_sites = pybedtools.BedTool.from_dataframe(
        windows[['chr', 'start', 'end', 'gene_name', 'enrichment_l2or_mean', 'strand']]
    ).sort()
    return binding_sites


def find_average_max_position(data_list):
    """
    Finds the average position (index) of the maximum value in a list.
    
    Args:
        data_list: A list of numerical values.
        
    Returns:
        The average index of all occurrences of the maximum value,
        or None if the list is empty.
    """
    if not data_list:
        return None
    
    max_value = max(data_list)
    
    # Find all indices where the maximum value appears
    max_indices = [i for i, value in enumerate(data_list) if value == max_value]
    
    # Calculate the average of the indices
    if max_indices:
        return int(sum(max_indices) / len(max_indices))
    else:
        return None


def get_sequence(fasta_file, chromosome, start, end, strand='+'):
    """Return a strand-oriented sequence from an indexed FASTA reference.

    fasta_file is the reference path and chromosome names its record. start
    and end are 1-based inclusive coordinates. strand is + or -; minus
    returns the reverse complement. Return a string; reference and coordinate
    errors propagate. pyfaidx may create a local reference index.
    """
    genome = Fasta(fasta_file)
    
    # Get sequence (pyfaidx uses 1-based coordinates)
    seq = genome[chromosome][start-1:end]
    
    # Reverse complement if needed
    if strand == '-':
        seq = seq.reverse.complement
    
    return str(seq)


def design_guide(sequence, strand, guide_length=20):
    midpoint_seq = int(len(sequence)/2)
    midpoint_guide = int(guide_length/2)
    offset = midpoint_seq - midpoint_guide
    guide = sequence[offset:offset+guide_length]
    return str(Seq(guide).reverse_complement())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=str, default=None, help="input circRNA text file containing a list of circRNA coordinates (in chr15:101235082|101235577 format).")
    parser.add_argument("--output", type=str, default=None, help="output text file containing guide sequences")
    parser.add_argument("--windows", type=str, default='/tscc/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/1.99.0/v1/output/reproducible_enriched_windows/RBM15_K562_ENCSR196INN.reproducible_enriched_windows.tsv.gz', help='reproducible enriched window.gz file. Default: /tscc/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/1.99.0/v1/output/reproducible_enriched_windows/RBM15_K562_ENCSR196INN.reproducible_enriched_windows.tsv.gz')
    parser.add_argument("--log2fold", type=float, default=5., help="filter reproducible enriched windows by log2(fold enrichment IP/IN). Default: 3")
    parser.add_argument("--guide-length", "--guide_length", type=int, default=20, help="Length of guide to design. Default: 20")
    parser.add_argument("--peak-size", "--peak_size", type=int, default=50., help="This script tries to determine region of highest enrichment within a window (\"peak center\"). Then expand to peak-size (default: 50)")
    parser.add_argument("--plus-bigwig", "--plus_bigwig", type=str, default='/tscc/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/1.99.0/v1/output/bigwigs/unscaled/plus/RBM15_K562_ENCSR196INN_IP_1.unscaled.plus.bw', help="bigwig files to determine coverage across enriched windows. Default: RBM15_K562_ENCSR196INN_IP_1.unscaled.plus.bw")
    parser.add_argument("--minus-bigwig", "--minus_bigwig", type=str, default='/tscc/projects/ps-yeolab5/rbp-portal/encode3/eclip/Skipper/1.99.0/v1/output/bigwigs/unscaled/minus/RBM15_K562_ENCSR196INN_IP_1.unscaled.minus.bw', help="bigwig files to determine coverage across enriched windows. Default: RBM15_K562_ENCSR196INN_IP_1.unscaled.minus.bw")
    parser.add_argument("--genome-fasta", "--genome_fasta", type=str, default='/tscc/projects/ps-yeolab3/bay001/annotations/GRCh38/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta', help='genome fasta file. Default: GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta')
    args = parser.parse_args()

    circrna_file = args.input
    output_file = args.output if args.output is not None else circrna_file + '.tsv'
    windows = args.windows
    plus_bigwig = args.plus_bigwig
    minus_bigwig = args.minus_bigwig
    genome_fasta = args.genome_fasta
    guide_length = args.guide_length
    if 'GRCh38' in genome_fasta or 'hg38' in genome_fasta:
        species = 'hg38'
    log2fold = args.log2fold
    peak_size = args.peak_size
    binding_sites = parse_eclip_sites(windows, log2fold=log2fold, region='CDS')
    
    eclip_cov = ReadDensity(pos=plus_bigwig, neg=minus_bigwig)
    peaks = []
    circrnas = []
    with open(circrna_file, 'r') as c:
        for line in c:
            circrna = coords_from_circ(line.strip())
            intersected_hits = binding_sites.intersect(circrna)
            print(f"Number of intersecting hits found for {line.strip()}: {len(intersected_hits)}")
            for interval in intersected_hits:
                coverage = eclip_cov.values(interval.chrom, interval.start, interval.end, interval.strand)
                coverage = [0 if math.isnan(x) else x for x in coverage]
                if interval.strand == '+':
                    highest_peak_start = interval.start + find_average_max_position(coverage)
                elif interval.strand == '-':
                    highest_peak_start = interval.end - find_average_max_position(coverage)
                peak = pybedtools.create_interval_from_list([interval.chrom, str(highest_peak_start), str(highest_peak_start+1), interval.name, interval.score, interval.strand])
                peaks.append(peak)
                circrnas.append(line.strip())
                # print(coverage)
                # print(f"HIGHEST_PEAK_START:{highest_peak_start}")
    peaks = pybedtools.BedTool(peaks)
    # expand peak by ~25bp each side
    slop_size = int(peak_size/2)
    peaks_expanded = peaks.slop(l=slop_size-1, r=slop_size, genome=species)
    peaks_expanded = peaks_expanded.merge(s=True, c='4,5,6', o='distinct,distinct,distinct').sort()
    data = []
    for peak, circrna in zip(peaks_expanded, circrnas):
        
        peak_sequence = get_sequence(genome_fasta, peak.chrom, peak.start, peak.end, peak.strand)  # corrected for strand
        guide = design_guide(peak_sequence, peak.strand, guide_length=guide_length)
        if 'TTTTTT' not in guide:
            data.append({
                'circRNA': circrna, 
                'peak': f"{peak.chrom} {peak.start} {peak.end} {peak.strand}", 
                'peak_sequence_strand_corrected': peak_sequence, 
                'guide': guide, 
                'guide_antisense': str(Seq(guide).reverse_complement())
            })
    data = pd.DataFrame(data)
    data.to_csv(output_file, sep='\t')
if __name__ == "__main__":
    main()

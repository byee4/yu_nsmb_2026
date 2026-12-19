#!/usr/bin/env python3
"""
rMATS 4.3 Output Summarizer

This script summarizes output files from rMATS 4.3, providing counts of significant
alternative splicing events and generating summary plots.

Usage:
    python rmats_summarizer.py --input_dir /path/to/rmats/output/ --fdr 0.05 --dPSI 0.1 --output_dir /path/to/output/

Requirements:
    pandas, matplotlib, seaborn, numpy
"""

import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from collections import Counter
import pybedtools as bt

def parse_arguments():
    """Parse the summarizer's input/output paths and significance thresholds.

    Returns:
        argparse.Namespace with input_dir, output_dir, and floating-point fdr
        and dPSI values. input_dir is required; other options have CLI defaults.

    Raises:
        SystemExit: For --help, invalid arguments, or a missing input_dir.
    """
    parser = argparse.ArgumentParser(description='Summarize rMATS 4.3 output files')
    parser.add_argument('--input_dir', required=True, help='Directory containing rMATS output files')
    parser.add_argument('--output_dir', default='rmats_summary', help='Directory to save summary results')
    parser.add_argument('--fdr', type=float, default=0.05, help='FDR threshold for significant events')
    parser.add_argument('--dPSI', type=float, default=0.1, 
                        help='Minimum absolute delta PSI threshold for significant events')
    return parser.parse_args()

def load_rmats_file(filepath):
    """Load a header-bearing, tab-delimited rMATS output table.

    Args:
        filepath: String or path-like location of the rMATS table.

    Returns:
        pandas.DataFrame preserving input fields with pandas type inference.
        Returns None with a printed diagnostic when the path is absent or the
        table cannot be read or parsed.
    """
    if not os.path.exists(filepath):
        print(f"Warning: File {filepath} doesn't exist")
        return None
    
    try:
        # rMATS outputs tab-delimited files
        df = pd.read_csv(filepath, sep='\t')
        return df
    except Exception as e:
        print(f"Error loading {filepath}: {e}")
        return None

def get_significant_events(df, fdr_threshold, dpsi_threshold, event_type, subset=True):
    """Filter rMATS events by FDR and absolute inclusion-level difference.

    df is a DataFrame with FDR, IncLevelDifference and ID. Retain FDR strictly
    below fdr_threshold and absolute difference at least dpsi_threshold.
    event_type labels the saved significant TSV. subset additionally merges
    overlapping junction regions using inclusion counts and bedtools; set
    False to keep all qualifying rows. Return (filtered_frame, counts), with
    up, down and total counts. Empty input yields (None, zero counts).
    A missing difference column yields the FDR-filtered rows and zero
    directional counts. Input/output and annotation errors propagate.
    """
    if df is None or df.empty:
        return None, {'up': 0, 'down': 0, 'total': 0}
    
    # Filter by FDR
    sig_df = df[df['FDR'] < fdr_threshold].copy()
    
    # Add direction of change based on IncLevelDifference
    if 'IncLevelDifference' in sig_df.columns:
        sig_df['direction'] = np.where(sig_df['IncLevelDifference'] > 0, 'up', 
                                     np.where(sig_df['IncLevelDifference'] < 0, 'down', 'no_change'))
        
        # Filter by absolute delta PSI
        sig_filtered = sig_df[abs(sig_df['IncLevelDifference']) >= dpsi_threshold]
        if subset:
            sig_filtered.reset_index(drop=True, inplace=True)
            sig_filtered = subset_events(sig_filtered, event_type)
            sig_filtered.sort_values(by='ID', inplace=True)
            sig_filtered.to_csv(f'significant_subset_{event_type}.tsv', sep='\t', index=True, header=True)
        else:
            sig_filtered.sort_values(by='ID', inplace=True)
            sig_filtered.to_csv(f'significant_{event_type}.tsv', sep='\t', index=True, header=True)
        # Count events by direction
        counts = {
            'up': sum(sig_filtered['direction'] == 'up'),
            'down': sum(sig_filtered['direction'] == 'down'),
            'total': len(sig_filtered)
        }
        
        return sig_filtered, counts
    else:
        print("Warning: IncLevelDifference column not found in dataframe")
        return sig_df, {'up': 0, 'down': 0, 'total': len(sig_df)}

def get_avg_inclusion_count(row):
    """Return mean inclusion-junction counts across both conditions.

    row is a pandas Series with IJC_SAMPLE_1 and IJC_SAMPLE_2 containing
    comma-delimited integer replicate counts. Average all replicates equally.
    Return None if either column is absent; invalid counts raise ValueError.
    """
    if 'IJC_SAMPLE_1' in row.index and 'IJC_SAMPLE_2' in row.index: # from rmats
        s1_replicates = row['IJC_SAMPLE_1'].split(',')
        s2_replicates = row['IJC_SAMPLE_2'].split(',')
        
        s1_replicates = [int(rep) for rep in s1_replicates]
        s2_replicates = [int(rep) for rep in s2_replicates]
        
        all_reps_sum = sum(s1_replicates) + sum(s2_replicates)
        all_reps_num = len(s1_replicates) + len(s2_replicates)
        return all_reps_sum / float(all_reps_num)

def get_jx_region_as_interval(row, x, event):
    """Return a BED6 junction interval for an rMATS annotation row.

    row supplies chr, strand and event-specific rMATS coordinate columns; x
    is the interval name and event is SE, MXE, RI, A3SS or A5SS. SE/MXE/RI
    span upstreamEE to downstreamES. A3SS uses flankingEE to shortES on plus
    and shortEE to flankingES on minus; A5SS reverses those choices. Return
    the pybedtools interval, or -1 for unsupported event names.
    """
    if event == 'SE' or event == 'MXE' or event == 'RI':
        interval = bt.create_interval_from_list(
            [row['chr'], row['upstreamEE'], row['downstreamES'], x, '0',
             row['strand']])
    elif event == 'A3SS':
        if row['strand']== '+':
            interval = bt.create_interval_from_list(
                [row['chr'], row['flankingEE'], row['shortES'], x, '0',
                 row['strand']])
        else:
            interval = bt.create_interval_from_list(
                [row['chr'], row['shortEE'], row['flankingES'], x, '0',
                 row['strand']]
            )
    elif event == 'A5SS':
        if row['strand'] == '+':
            interval = bt.create_interval_from_list(
                [row['chr'], row['shortEE'], row['flankingES'], x, '0',
                 row['strand']])
        else:
            interval = bt.create_interval_from_list(
                [row['chr'], row['flankingEE'], row['shortES'], x, '0',
                 row['strand']])
    else:
        print("Invalid event")
        return -1
    return interval

def determine_event_to_keep(df, indices):
    """

    Parameters
    ----------
    df : pandas.DataFrame
        given a DataFrame and valid indices, return the row with
        the highest average inclusion junction count (avgIJC). This dataframe
        must contain a column describing the average IJC (avgIJC).
    indices : basestring
        string representation of comma-delimited list of indices

    Returns
    -------
    index of the row with the highest avgIJC
    """
    indices = str(indices)
    indices = indices.split(',')
    max_avg = 0
    max_idx = -1
    for ix in indices:
        if df['avgIJC'][int(ix)] > max_avg:
            max_avg = df['avgIJC'][int(ix)]
            max_idx = int(ix)
    return max_idx
    
def subset_events(starting_df, e, t='rmats'):
    """ append average IJC column to dataframe """
    starting_df['avgIJC'] = starting_df.apply(get_avg_inclusion_count, axis=1)
    """ dataframe to bedtool conversion """
    bedtools = []
    for ix, row in starting_df.iterrows():
        if t == 'rmats':
            bedtools.append(get_jx_region_as_interval(row, ix, e))
        elif t == 'eric':
            bedtools.append(get_jx_region_as_interval_eric(row, ix, e))
    df_as_bedtool = bt.BedTool(bedtools)
    df_as_bedtool_sorted = df_as_bedtool.sort()

    """ categorically bins indices of bedtools that overlap each other """
    """
        resulting dataframe will be a BED3 file with merged coordinates, plus
        an extra column ('name') containing the indices of each bedtool
        that overlaps these coordinates.
    """
    merged_w_index = df_as_bedtool_sorted.merge(o='collapse', c=4).to_dataframe()
    """ build a list of indices to keep (one for each merged region) """
    indices_to_keep = []
    for x in merged_w_index.index:
        indices_to_keep.append(
            determine_event_to_keep(
                starting_df,
                merged_w_index['name'][x]
            )
        )
    final_subset = starting_df.iloc[indices_to_keep]
    del final_subset['avgIJC']

    return final_subset

def create_summary_plots(results, output_dir, fdr, dpsi):
    """Write rMATS count and volcano plots under output_dir.

    results maps event types to df and counts entries (up, down, total).
    fdr and dpsi mark significance boundaries, using FDR < fdr and absolute
    difference >= dpsi. Write significant_events_barplot.png and one volcano
    PNG per nonempty event table with IncLevelDifference. The table gains a
    significant column. Return None; plotting and filesystem errors propagate.
    """
    os.makedirs(output_dir, exist_ok=True)
    
    # Extract event types and counts
    event_types = list(results.keys())
    up_counts = [results[et]['counts']['up'] for et in event_types]
    down_counts = [results[et]['counts']['down'] for et in event_types]
    
    # Bar plot of significant events by type and direction
    plt.figure(figsize=(10, 6))
    x = np.arange(len(event_types))
    width = 0.35
    
    plt.bar(x - width/2, up_counts, width, label='Upregulated', color='firebrick')
    plt.bar(x + width/2, down_counts, width, label='Downregulated', color='steelblue')
    
    plt.xlabel('Event Type')
    plt.ylabel('Number of Significant Events')
    plt.title(f'Significant Alternative Splicing Events\n(FDR < {fdr}, |ΔPSI| ≥ {dpsi})')
    plt.xticks(x, event_types)
    plt.legend()
    plt.tight_layout()
    
    plt.savefig(os.path.join(output_dir, 'significant_events_barplot.png'), dpi=300)
    plt.close()
    
    # Create volcano plots for each event type
    for event_type, data in results.items():
        if data['df'] is not None and not data['df'].empty and 'IncLevelDifference' in data['df'].columns:
            plt.figure(figsize=(8, 6))
            
            # Add significance column
            data['df']['significant'] = (data['df']['FDR'] < fdr) & (abs(data['df']['IncLevelDifference']) >= dpsi)
            
            # Plot points
            plt.scatter(
                data['df'].loc[~data['df']['significant'], 'IncLevelDifference'],
                -np.log10(data['df'].loc[~data['df']['significant'], 'FDR']),
                alpha=0.5, s=10, color='gray', label='Not Significant'
            )
            plt.scatter(
                data['df'].loc[data['df']['significant'], 'IncLevelDifference'],
                -np.log10(data['df'].loc[data['df']['significant'], 'FDR']),
                alpha=0.8, s=15, color='red', label='Significant'
            )
            
            # Add threshold lines
            plt.axhline(-np.log10(fdr), color='black', linestyle='--', alpha=0.5)
            plt.axvline(dpsi, color='black', linestyle='--', alpha=0.5)
            plt.axvline(-dpsi, color='black', linestyle='--', alpha=0.5)
            
            plt.xlabel('ΔPSI')
            plt.ylabel('-log10(FDR)')
            plt.title(f'Volcano Plot: {event_type}')
            plt.legend()
            
            plt.savefig(os.path.join(output_dir, f'volcano_plot_{event_type}.png'), dpi=300)
            plt.close()

def generate_summary_table(results, output_dir):
    """Save and format event counts from results.

    results maps event types to df and counts entries; counts contains up,
    down and total. output_dir must exist and receives rmats_summary.csv.
    Return a display string containing the same counts. File and schema
    errors propagate.
    """
    summary_data = []
    
    for event_type, data in results.items():
        summary_data.append({
            'Event_Type': event_type,
            'Total_Events': len(data['df']) if data['df'] is not None else 0,
            'Significant_Events': data['counts']['total'],
            'Upregulated': data['counts']['up'],
            'Downregulated': data['counts']['down']
        })
    
    summary_df = pd.DataFrame(summary_data)
    
    # Save to CSV
    summary_df.to_csv(os.path.join(output_dir, 'rmats_summary.csv'), index=False)
    
    # Return as string for display
    summary_str = "rMATS Summary Results\n"
    summary_str += "=" * 80 + "\n"
    summary_str += summary_df.to_string(index=False)
    summary_str += "\n" + "=" * 80
    
    return summary_str

def main():
    """Main function to summarize rMATS results."""
    args = parse_arguments()
    
    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)
    
    # Define rMATS event types and file patterns
    event_types = ['SE', 'A5SS', 'A3SS', 'MXE', 'RI']
    results = {}
    
    # Process each event type
    for event_type in event_types:
        file_path = os.path.join(args.input_dir, f'{event_type}.MATS.JC.txt')
        df = load_rmats_file(file_path)
        if df is not None:
            significant_df, counts = get_significant_events(df, args.fdr, args.dPSI, event_type)
            results[event_type] = {
                'df': df,
                'significant_df': significant_df,
                'counts': counts
            }
            
            # Save significant events to file
            if significant_df is not None and not significant_df.empty:
                out_file = os.path.join(args.output_dir, f'significant_{event_type}_events.csv')
                significant_df.to_csv(out_file, index=False)
                print(f"Saved {counts['total']} significant {event_type} events to {out_file}")
    
    # Create summary plots
    create_summary_plots(results, args.output_dir, args.fdr, args.dPSI)
    
    # Generate and print summary table
    summary_table = generate_summary_table(results, args.output_dir)
    print(summary_table)
    
    print(f"\nAll summary results saved to {args.output_dir}")

if __name__ == "__main__":
    main()

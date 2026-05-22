#!/usr/bin/env python

######
INFO = "amplicon_per_read.py"
__version__ = "0.1"
######

"""
Title:          amplicount.py
Author:         P.D. Koopman
Date:           11-01-2022 (dd-mm-yyyy)
Description:    Parse kma output to determine variable subregions per organism
"""

import pandas as pd
import argparse


def parse_args():
    """
    Parse commandline arguments
    Input:
    Output:
    args - argparse object, contains arguments provided by user
    """
    parser = argparse.ArgumentParser(description=INFO,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--fragmenttable", required=True,
                        help="Path to the csv containing amplicon counts")
    parser.add_argument("-s", "--samplename", required=True,
                        help="Sample name for which the amplicons are counted")

    # Parse the arguments
    arguments = parser.parse_args()
    return arguments


def read_fragment_table(path):
    """
    This will parse the amplicon table
    Input:
    path - string, path to kma fragment output file
    Output:
    frag_df - pandas df, dataframe containing the counts for all amplicons involved
    """
    frag_df = pd.read_csv(path, delimiter="\t", header=None,
                          names=['sequence', 'equal_templates', 'score', 'startpos', 'endpos',
                                 'organism', 'full_readid', 'hmm_1', 'hmm_2'])
    frag_df.drop(labels=['hmm_1', 'hmm_2'], axis='columns', inplace=True)
    return frag_df


def map_reads_to_amplicons(df):
    """
    This will use kma frag output to map each read with the respective amplicon it belongs to
    Input:
    df - pandas df, dataframe containing the lines of the kma output frag file
    amplicon_df - pandas df, dataframe containing amplicon name, start- and end position
    Output:
    amp_per_read, dataframe containing every read identifier with the mapped amplicon
    """
    # Split the read id into id + orientation
    df[['readid', 'orientation']] = df['full_readid'].str.split(" ", expand=True)

    # Select reads with only forward or reverse component (only used as data inspection tool)
    single_reads = df.drop_duplicates(subset='readid', keep=False)

    # Only keep reads with forward and reverse
    df = df[df.duplicated(['readid'], keep=False)]

    # Separate forward and reverse reads
    forward_reads = df.loc[df['orientation'].str.startswith('1')].copy()
    reverse_reads = df.loc[df['orientation'].str.startswith('2')].copy()

    # TODO import and parse ranges file
    forward_ranges = [[-50, 300, 500, 700, 900, 1300, 1700], ['V1-2', 'V3', 'V4', 'V5', 'V6', 'V9']]
    reverse_ranges = [[300, 450, 750, 950, 1100, 1450, 1700], ['V1-2', 'V3', 'V4', 'V5', 'V6', 'V9']]

    # Add column with amplicon annotation to each read
    forward_reads['amplicon'] = pd.cut(forward_reads['startpos'], bins=forward_ranges[0],
                                       labels=forward_ranges[1], right=True, include_lowest=True)
    reverse_reads['amplicon'] = pd.cut(reverse_reads['endpos'], bins=reverse_ranges[0],
                                       labels=reverse_ranges[1], right=True, include_lowest=True)

    # Combine forward and reverse reads again to obtain full dataframe with amplicon annotation
    amp_per_read = pd.concat([forward_reads[['readid', 'orientation', 'amplicon']],
                             reverse_reads[['readid', 'orientation', 'amplicon']]],
                             axis=0).sort_values(by='readid')
    amp_per_read['full_readid'] = amp_per_read['readid'] + ' ' + amp_per_read['orientation']
    amp_per_read.drop(labels=['readid', 'orientation'], axis='columns', inplace=True)

    return amp_per_read


if __name__ == "__main__":
    args = parse_args()

    # Read and parse the fragment table
    fragment_table = read_fragment_table(args.fragmenttable)
    annotated_reads = map_reads_to_amplicons(fragment_table)
    annotated_reads.to_csv(f"{args.samplename}_amp_annot.csv", sep='\t', index=False)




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
import matplotlib.pyplot as plt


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
    frag_df = pd.read_csv(path, delimiter="\t", header=None)
    return frag_df

def annotate_fragment_table(df, sample_name):
    """
    This will plot amplicon counts in a barplot
    Input:
    df - pandas df, dataframe containing the counts for all amplicons involved
    Output:
    frag_df_annot, dataframe containing the original information and the V-region information in the final column
    """
    df[[6, 7]] = df[6].str.split(" ", expand=True)
    df.columns = ['sequence', 'equal_templates', 'score', 'startpos', 'endpos', 'organism', 'readid', 'orientation']

    # Select reads with only forward or reverse component
    single_reads = df.drop_duplicates(subset='readid', keep=False)

    # Only keep reads with forward and reverse
    df = df[df.duplicated(['readid'], keep=False)]


    forward_reads = df.loc[df['orientation'].str.startswith('1')]
    reverse_reads = df.loc[df['orientation'].str.startswith('2')]
    read_ranges_df = pd.merge(forward_reads.drop(columns='endpos'), reverse_reads[['sequence', 'endpos', 'readid']], on='readid')
    read_ranges_df['fragment_length'] = read_ranges_df['endpos'] - read_ranges_df['startpos']
    read_ranges_df.sort_values(by="fragment_length", inplace=True)

    startpos_counts = forward_reads['startpos'].value_counts().sort_index()
    full_startpos_counts = startpos_counts.reindex(list(range(-50,
                                                              1700)), fill_value=0)
    endpos_counts = reverse_reads['endpos'].value_counts().sort_index()
    full_endpos_counts = endpos_counts.reindex(list(range(0,
                                                          1700)), fill_value=0)
    startpos_sum = full_startpos_counts.sum()
    endpos_sum = full_endpos_counts.sum()

    plt.rcParams["font.size"] = "5"

    # startplot = full_startpos_counts.plot.bar()
    # for i, label in enumerate(startplot.get_xticklabels()):
    #     if (i % 50) != 0:
    #         label.set_visible(False)
    # plt.savefig(f"{sample_name}_startpos_counts.pdf")
    # plt.clf()

    endplot = full_endpos_counts.plot.bar()
    for i, label in enumerate(endplot.get_xticklabels()):
        if (i % 50) != 0:
            label.set_visible(False)
    plt.savefig(f"{sample_name}_endpos_counts.pdf")

if __name__ == "__main__":
    args = parse_args()

    # Read and parse the fragment table
    fragment_table = read_fragment_table(args.fragmenttable)
    annotate_fragment_table(fragment_table, args.samplename)



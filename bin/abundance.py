#!/usr/bin/env python

######
INFO = "anbundance.py"
__version__ = "0.1"
######

"""
Title:          abundance.py
Author:         J.P.M. Coolen
Date:           30-06-2022 (dd-mm-yyyy)
Description:    calculate abundance
"""

import pandas as pd
import numpy as np
import argparse
import os
import re


def parse_args():
    """
        Argument parser
    """
    parser = argparse.ArgumentParser(description=INFO, \
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mapstat", type=str, required=True,
                        help=",mapstat output of KMA"),
    parser.add_argument("--res", type=str, required=True,
                        help=",.res output of KMA"),
    parser.add_argument("--frag", required=True,
                        help=",.frag.gz output of KMA"),
    parser.add_argument("--ampmap", required=True,
                        help=",mapped amplicon for each read"),
    parser.add_argument("--mindepth", required=False, default=1, type=int,
                        help=",minimum depth for filtered results"),
    parser.add_argument("--minfragments", required=False, default=100, type=int,
                        help=",minimum fragmentcount for filtered results"),
    parser.add_argument("--minamps", required=False, default=3, type=int,
                        help=",minimum amplicons present for filtered results"),
    parser.add_argument("--minabundance", required=False, default=0.01, type=float,
                        help=",minimum abundance for filtered results"),
    parser.add_argument("--mincoverage", required=False, default=30.0, type=float,
                        help=",minimum coverage for filtered results")
    parser.add_argument("-v", "--version", action="version",
                        version="%(prog)s {version}".format(version=__version__))

    # parse all arguments
    args = parser.parse_args()

    return args


def read_res(res):
    df = pd.read_csv(res, sep='\t', index_col=0, encoding='latin1')

    return (df)


def read_frag(path):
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


def calc_abundance(input, res):
    with open(input) as mapfile:
        fragments_line = mapfile.readlines()[3]
    total_frags = re.split(r'(\t|\n)', fragments_line)[2]
    df_stats = pd.read_csv(input, sep='\t', index_col=0, header=6, encoding='latin1')
    res['fragmentCount'] = df_stats['fragmentCount']
    res['abundance'] = df_stats['fragmentCount'] / int(total_frags)

    return (res)


def map_organism_amplicon(frag_df, amp_per_read):
    """
    This will map the amount of each amplicon per organism
    Input:
    frag_df - pandas df, contains the data of the kma frag output file
    amp_per_read - pandas df, contains all reads mapped to the amplicons
    Output:
    amp_per_organism - pandas df, contains all organisms mapped to amplicons
    """
    amp_per_organism = pd.merge(frag_df, amp_per_read, on="full_readid")

    return amp_per_organism[['organism', 'amplicon']]


def count_amp_per_organism(frag_ampmap):
    """
    This will map the amount of each amplicon per organism
    Input:
    frag_df - pandas df, contains the data of the kma frag output file
    amp_per_read - pandas df, contains all reads mapped to the amplicons
    Output:
    amp_per_organism - pandas df, contains all organisms mapped to amplicons
    """
    # Count amplicons per organism redundantly
    org_amp_counts = frag_ampmap.value_counts().rename_axis(['organism', 'amplicon']).reset_index(name='counts')
    amp_per_organism = org_amp_counts.pivot_table(index='organism', columns='amplicon', values='counts', fill_value=0)

    # Count amplicons per organism non-redundantly
    frag_ampmap_nr = frag_ampmap.copy()
    frag_ampmap_nr[['id', 'organism', 'species2', 'subspecies']] = frag_ampmap_nr['organism'].str.split(" ",
                                                                                                        n=3,
                                                                                                        expand=True)
    frag_ampmap_nr['species2'].fillna("", inplace=True)
    frag_ampmap_nr['organism'] = frag_ampmap_nr['organism'] + ' ' + frag_ampmap_nr['species2']
    frag_ampmap_nr.drop(labels=['id', 'species2', 'subspecies'], axis='columns', inplace=True)
    org_amp_counts_nr = frag_ampmap_nr.value_counts().rename_axis(['organism', 'amplicon']).reset_index(name='counts')
    amp_per_organism_nr = org_amp_counts_nr.pivot_table(index='organism', columns='amplicon',
                                                        values='counts', fill_value=0)
    amp_per_organism_nr['amp_frags'] = amp_per_organism_nr.sum(axis=1)
    return amp_per_organism, amp_per_organism_nr


def combine_abundance_amplicons(abun_res, amp_per_organism, amp_per_organism_nr):
    """
    This will combine the kma res output including abundance with amplicon count per organism
    Input:
    abun_res - pandas df, contains the res output of kma including abundance
    amp_per_organism - pandas df, contains all organisms mapped to amplicons
    amp_per_organism_nr - pandas df, contains all organisms mapped to amplicons, non redundantly
    """
    # Match redundantly
    abun_amp_res = pd.merge(abun_res, amp_per_organism, left_index=True, right_index=True)

    # Match non-redundantly
    abun_res_nr = abun_res.copy().reset_index().sort_values(by='fragmentCount', ascending=False)
    abun_res_nr[['id', '#Template', 'species2', 'subspecies']] = abun_res_nr['#Template'].str.split(" ",
                                                                                                    n=3,
                                                                                                    expand=True)
    abun_res_nr.fillna("", inplace=True)
    abun_res_nr['#Template'] = abun_res_nr['#Template'] + ' ' + abun_res_nr['species2']
    abun_res_nr.drop(labels=['id', 'species2', 'subspecies'], axis='columns', inplace=True)
    abun_res_nr.drop_duplicates(subset='#Template', keep='first', inplace=True)
    abun_res_nr.set_index('#Template', inplace=True)
    abun_amp_res_nr = pd.merge(abun_res_nr, amp_per_organism_nr, left_index=True, right_index=True)

    return abun_amp_res, abun_amp_res_nr


def filter_res_table(res_df, amplicon_list, mindepth, minfragment, minamp, minabundance, mincoverage):
    """
    This will filter a results dataframe to only show data that passes certain criteria.
    Input:
    res_df - pandas df, kma results dataframe annotated with abundance (and possibly amplicons)
    Output:
    filter_res_df - pandas df, filtered kma results dataframe
    """
    filter_params = {'Depth': mindepth, 'fragmentCount': minfragment, 'amp_count': minamp, 'abundance': minabundance,
                     'Template_Coverage': mincoverage}
    res_df['amp_count'] = res_df[amplicon_list].select_dtypes(np.number).ge(10).sum(axis=1)
    filter_res_df = res_df.copy()
    for param in filter_params:
        filter_res_df = filter_res_df[res_df[param] >= filter_params[param]]
    filter_res_df['amp_abundance'] = filter_res_df['amp_frags'] / sum(filter_res_df['amp_frags'])
    return filter_res_df


if __name__ == "__main__":
    # load arguments set global workdir
    args = parse_args()
    res = read_res(args.res)

    # Annotate and count amplicons per organism
    frag = read_frag(args.frag)
    ampmap = pd.read_csv(args.ampmap, sep='\t')
    ampmap_frag = map_organism_amplicon(frag, ampmap)
    ampcount_res, ampcount_res_nr = count_amp_per_organism(ampmap_frag)

    # Calculate abundance per organism and add amplicon counts to res
    res = calc_abundance(args.mapstat, res)
    full_res, full_res_nr = combine_abundance_amplicons(res, ampcount_res, ampcount_res_nr)

    # Perform additional filtering on the non-redundant set
    amplicon_list = ampmap_frag.drop_duplicates(subset='amplicon', ignore_index=True)['amplicon'].dropna().to_list()
    full_res_nr = filter_res_table(full_res_nr, amplicon_list,
                                   args.mindepth, args.minfragments, args.minamps, args.minabundance, args.mincoverage)

    # Write res.full and res.nonredundant to csv
    full_res.to_csv(f'{args.res}.full', sep="\t", index_label="#Template")
    full_res_nr.to_csv(f'{args.res}.nonredundant', sep="\t", index_label="#Template")

    print("Finished")

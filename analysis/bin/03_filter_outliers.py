#!/usr/bin/env python3
#  Copyright 2026 Jan Gorodkin, Ying Sun
#
#  Use of this software is governed by the Business Source License
#  included in the file licenses/BSL.txt.
#-
#  As of the Change Date specified in that file, in accordance with
#  the Business Source License, use of this software will be governed
#  by the Apache License, Version 2.0, included in the file
#  licenses/APL.txt.

import sys
import pandas as pd

def read_outliers(filename):
    outliers = pd.read_csv(filename, header = None)[0].tolist()
    return outliers

def read_TADs(filename, outliers):
    df = pd.read_csv(filename, sep = '\t', header = None)
    df.columns = ['chrom', 'start', 'end', 'labels']
    df = df[~df['labels'].isin(outliers)]
    return df

def read_kmers(filename, outliers):
    df = pd.read_csv(filename, sep = '\t', header = 0, compression = 'gzip')
    df = df[~df['labels'].isin(outliers)]
    return df

def save_tad(df):
    output = 'TAD_boundary_dataset.tsv'
    df.to_csv(output, sep = '\t', header = False, index = False)

def save_kmer(df):
    output = 'dataset_kmer.tsv.gz'
    df.to_csv(output, sep = '\t', header = True, index = False, compression = 'gzip')

def main():
    filename_outliers, filename_tad, filename_kmer = sys.argv[1:]
    outliers = read_outliers(filename_outliers)
    df_tad = read_TADs(filename_tad, outliers)
    df_kmer = read_kmers(filename_kmer, outliers)
    save_tad(df_tad)
    save_kmer(df_kmer)

if __name__ == '__main__':
    main()

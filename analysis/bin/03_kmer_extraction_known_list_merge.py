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

import glob
import pandas as pd

def main():
    dfs = []
    for filename in glob.glob('./tmp*'):
        df = pd.read_csv(filename, sep = '\t', header = 0, index_col = 0, compression = 'gzip')
        dfs.append(df)
    df = pd.concat(dfs, axis = 1)
    kmers = df.columns
    sorted_kmers = sorted(kmers, key=lambda kmer: (len(kmer), kmer))
    df = df[sorted_kmers]
    output = 'dataset_kmer.tsv.gz'
    df.to_csv(output, sep = '\t', header = True, index = True, compression = 'gzip')

if __name__ == '__main__':
    main()

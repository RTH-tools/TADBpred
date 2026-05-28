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

import pandas as pd

def read_file(filename):
    df = pd.read_csv(filename, sep = '\t', header = None, index_col = 0, nrows = 2000)
    raw_kmers = df[1].to_dict()
    return raw_kmers

def complementary_reverse(seq):
    seq = seq[::-1]
    trantab = str.maketrans('ACGTacgtRYMKrymkVBHDvbhd', 'TGCAtgcaYRKMyrkmBVDHbvdh')
    seq_cr = seq.translate(trantab)
    return seq_cr

def merge_kmers(raw_kmers):
    whole_kmers, clean_kmers, others = [], {}, []
    for kmer in raw_kmers:
        kmer_cr = complementary_reverse(kmer)
        if not kmer_cr in raw_kmers:
            others.append(kmer)
            continue
        if not kmer in whole_kmers and not kmer_cr in whole_kmers:
            whole_kmers.append(kmer)
            whole_kmers.append(kmer_cr)
            clean_kmers[tuple(sorted([kmer, kmer_cr]))] = 0
    return clean_kmers, others

def merge_kmer_counts(raw_kmers, clean_kmers):
    for kmer, kmer_cr in clean_kmers:
        clean_kmers[(kmer, kmer_cr)] = raw_kmers[kmer] + raw_kmers[kmer_cr]
    clean_kmers_sorted = sorted(clean_kmers.items(),key = lambda x:x[1],reverse = True)
    return clean_kmers_sorted

def print_result(clean_kmers_sorted):
    output = 'kmer.list'
    with open(output, 'w') as w:
        for i, ((kmer, kmer_cr), count) in enumerate(clean_kmers_sorted):
            if i < 250:
                print(kmer, file = w)

if __name__ == '__main__':
    filename = 'raw/sequence_result.sorted'
    raw_kmers = read_file(filename)
    clean_kmers, others = merge_kmers(raw_kmers)
    clean_kmers_sorted = merge_kmer_counts(raw_kmers, clean_kmers)
    print_result(clean_kmers_sorted)

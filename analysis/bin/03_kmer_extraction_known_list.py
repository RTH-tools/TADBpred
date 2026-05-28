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

import re
import sys
import pandas as pd

def read_sequence(filename):
    seq_id, seqs = '', {}
    with open(filename) as f:
        for line in f:
            line = line.rstrip()
            if line[0] == '>':
                seq_id = line[1:]
            else:
                seqs[seq_id] = line
    return seqs

def read_kmer(filename):
    kmers = pd.read_csv(filename, header = None)[0].tolist()
    return kmers

def reverse_complementary(sequence):
    reverse_sequence = sequence[::-1]
    complement = reverse_sequence.maketrans("ACGT", "TGCA")
    reverse_complement_sequence = reverse_sequence.translate(complement)
    return reverse_complement_sequence

def one_kmer_count(seq, kmer):
    count = sum(1 for _ in re.finditer(f'(?={kmer})', seq))
    return count

def calculate_kmer_feature(seq, kmer):
    re_seq = reverse_complementary(seq)
    count = one_kmer_count(seq, kmer) + one_kmer_count(re_seq, kmer)
    return count

def create_kmers(seqs, kmers):
    df = []
    for seq in seqs.values():
        kmer_features = [calculate_kmer_feature(seq, i) for i in kmers]
        df.append(kmer_features)
    df = pd.DataFrame(df, index = seqs.keys(), columns = kmers)
    return df

def save_matrix(df, output):
    df.index.name = 'labels'
    df.to_csv(output, sep = '\t', header = True, index = True, compression = 'gzip')

def main():
    filename_seq, filename_kmer, output = sys.argv[1:]
    seqs = read_sequence(filename_seq)
    kmers = read_kmer(filename_kmer)
    df = create_kmers(seqs, kmers)
    save_matrix(df, output)

if __name__ == '__main__':
    main()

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

import os
import sys
import math

def create_kmer(k):
    nucls = ['A', 'T', 'G', 'C']
    kmers = nucls
    while True:
        if len(kmers) == math.pow(4, k):
            break
        tmp = []
        for kmer in kmers:
            for n in nucls:
                tmp.append(kmer+n)
        kmers = tmp
    return kmers

def complementary_reverse(seq):
    seq = seq[::-1]
    trantab = str.maketrans('ACGTacgtRYMKrymkVBHDvbhd', 'TGCAtgcaYRKMyrkmBVDHbvdh')
    seq_cr = seq.translate(trantab)
    return seq_cr

def merge_kmers(raw_kmers):
    whole_kmers, clean_kmers = [], []
    for kmer in raw_kmers:
        kmer_cr = complementary_reverse(kmer)
        if not kmer in whole_kmers and not kmer_cr in whole_kmers:
            whole_kmers.append(kmer)
            whole_kmers.append(kmer_cr)
            clean_kmers.append((sorted([kmer, kmer_cr])))
    return clean_kmers

def print_result(clean_kmers):
    path = f'{k}mer'
    if not os.path.exists(path): os.makedirs(path)
    output = f'{path}/kmer.list'
    w = open(output, 'w')
    for (kmer, kmer_cr) in clean_kmers:
        print(kmer, file = w)

if __name__ == '__main__':
    k = int(sys.argv[1])
    raw_kmers = create_kmer(k)
    clean_kmers = merge_kmers(raw_kmers)
    print_result(clean_kmers)

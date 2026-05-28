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
import gzip
import bioframe

def print_set_key_dic(dic, outfile, mode = 'w'):
    with open(outfile, mode) as w:
        for key in dic:
            k1, k2, k3 = key
            print(k1, k2, k3, dic[key], sep = '\t', file = w)

def read_tad_boundary(filename):
    tad_boundaries = {}
    with open(filename) as f:
        for line in f:
            line = line.rstrip()
            chrom, point = line.split('\t')
            tad_boundaries[(chrom, int(point))] = 1
    return tad_boundaries

def read_reference_genome(filename):
    genomes = {}
    with gzip.open(filename, 'rt') as f:
        chrom = None
        seq = None
        for line in f:
            line = line.rstrip()
            if line[0] == '>':
                if seq:
                    genomes[chrom] = seq
                chrom = line[1:].split()[0]
                seq = None
            else:
                line = line.upper()
                if seq:
                    seq += line
                else:
                    seq = line
        genomes[chrom] = seq
    return genomes

def positive_dataset(tad_boundaries, genomes, length, resolution):
    positives, seqs = {}, {}
    flag = 0
    chromsizes = bioframe.fetch_chromsizes('hg38')
    for chrom, point in tad_boundaries:
        start = int(point + resolution/2 - length/2)
        end = int(point + resolution/2 + length/2)
        sequence = genomes[chrom][start:end]
        flag += 1
        if not re.search(r'N', sequence):
            if 0 <= start < end <= chromsizes[chrom]:
                positives[(chrom, start, end)] = 'Y'+str(flag)
                seqs['Y'+str(flag)] = sequence
    return positives, seqs

def print_seqs(seqs):
    output = f'sequence.fasta'
    with open(output, 'w') as w:
        for k, v in seqs.items():
            print(f'>{k}', v, sep = '\n', file = w)

def create_tads_dataset(filename, reference_genome, length, resolution):
    tad_boundaries = read_tad_boundary(filename)
    genomes = read_reference_genome(reference_genome)
    positives, seqs = positive_dataset(tad_boundaries, genomes, length, resolution)
    print_set_key_dic(positives, outfile = 'TADs_positive_dataset.txt')
    print_seqs(seqs)

if __name__ == '__main__':
    reference_genome = sys.argv[1]
    length, resolution = map(int, sys.argv[2:])
    create_tads_dataset('TADs_boundary.txt', reference_genome, length, resolution)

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
import copy
import pandas as pd

def obtain_remove_file():
    filename = sys.argv[2]
    remove_files = []
    if os.path.exists(filename):
        remove_files = pd.read_csv(filename, header = None)[0].tolist()
    return remove_files

def two_key_dic(dic, k1, k2, value = 1):
    if not k1 in dic:
        dic[k1] = {}
    dic[k1][k2] = value

def two_key_dic_list(dic, k1, k2, value = 1):
    if not k1 in dic:
        dic[k1] = {}
    if not k2 in dic[k1]:
        dic[k1][k2] = []
    dic[k1][k2].append(value)

def cum_dic(dic, k):
    if k in dic:
        dic[k] += 1
    else:
        dic[k] = 1

def read_boundaries(filename, references):
    with open(filename) as f:
        for line in f:
            line = line.rstrip()
            a = line.split()
            chrom, point = a[:2]
            name = filename.split('/')[-1]
            two_key_dic_list(references, chrom, int(point), name)

def get_boundaries(remove_files):
    references = {} #dict: key1: chrom; key2: boundary; value: source
    references_points = {} #dict: key1: #source; key2: chrom; value: list of boundaries
    for i in range(3, len(sys.argv)):
        filename = sys.argv[i]
        name = filename.split('/')[-1]
        if name in remove_files: continue
        read_boundaries(filename, references)
    for chrom in references:
        for point in sorted(references[chrom].keys()):
            length = len(references[chrom][point])
            two_key_dic_list(references_points, length, chrom, point)
    return references, references_points

def print_boundaries(references, output):
    with open(output, 'w') as w:
        for chrom in references:
            for point in sorted(references[chrom].keys()):
                print(chrom, point, len(references[chrom][point]), '~'.join(sorted(references[chrom][point])), sep = '\t', file = w)

def merge(boundaries, references, deleted_boundaries, chrom, point, bin_size):
    #for one boundary: keep it in boundaries and put neighboring ones in deleted_list
    if not (chrom, point) in deleted_boundaries:
        deleted_list = []
        site_list = [bin_size * i + point - bin_size*5 for i in range(11) if i != 5]
        for site in site_list:
            if site in references[chrom]:
                if not (chrom, site) in deleted_boundaries:
                    deleted_boundaries[(chrom, site)] = 1
                    deleted_list.append(site)
        if deleted_list:
            for site in deleted_list:
                boundaries[chrom][point] = list(set(boundaries[chrom][point] + references[chrom][site]))

def get_merged_boundaries(boundaries, deleted_boundaries):
    merged_boundaries = {}
    for chrom in boundaries:
        for point in sorted(boundaries[chrom]):
            if not (chrom, point) in deleted_boundaries:
                two_key_dic(merged_boundaries, chrom, point, sorted(boundaries[chrom][point]))
    return merged_boundaries

def merge_boundaries(references, references_points, bin_size):
    deleted_boundaries = {}
    boundaries = copy.deepcopy(references)
    for length in sorted(references_points.keys(), reverse = True):
        for chrom in references_points[length]:
            for point in sorted(references_points[length][chrom], reverse = False):
                merge(boundaries, references, deleted_boundaries, chrom, point, bin_size)
    merged_boundaries = get_merged_boundaries(boundaries, deleted_boundaries)
    return merged_boundaries

if __name__ == '__main__':
    bin_size = int(sys.argv[1])
    remove_files = obtain_remove_file()
    references, references_points = get_boundaries(remove_files)
    print_boundaries(references, 'step1_boundaries_before_merge.txt')
    merged_boundaries = merge_boundaries(references, references_points, bin_size)
    print_boundaries(merged_boundaries, 'step2_boundaries_after_merge.txt')

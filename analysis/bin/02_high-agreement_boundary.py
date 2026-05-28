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

def cum_dic(dic, key):
    if not key in dic:
        dic[key] = 0
    dic[key] += 1

def file_count_boundaries(file_lists, file_dics):
    for name in file_lists:
        cum_dic(file_dics, name)

def read_file(filename, cutoff):
    boundaries = {}
    file_dics = {}
    with open(filename) as f:
        for line in f:
            line = line.rstrip()
            chrom, point, number, filenames = line.split('\t')
            if int(number) >= cutoff:
                file_lists = filenames.split('~')
                boundaries[(chrom, int(point))] = 1
                file_count_boundaries(file_lists, file_dics)
    total = len(boundaries)
    file_dics = {k: v/total for k,v in file_dics.items()}
    df = pd.DataFrame.from_dict(file_dics, orient = 'index', columns = ['percentage'])
    df = df.reset_index().rename(columns = {'index': 'file'})
    df = df.sort_values(by = 'percentage', ascending = False)
    df.to_csv(f'high-agreement_result.txt', sep = '\t', header = True, index = False)
    return df, total

if __name__ == '__main__':
    filename, cutoff = sys.argv[1:]
    cutoff = int(cutoff)
    df, number = read_file(filename, cutoff)

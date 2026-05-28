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

def get_output(filename):
    name = filename.split('/')[-1]
    output = name
    return output

def extract_boundaries(filename, output):
    boundaries = {}
    with open(filename) as f:
        for line in f:
            line = line.rstrip()
            a = line.split('\t')
            boundaries[(a[0], int(a[1]))] = 1
            boundaries[(a[0], int(a[2]))] = 1
    with open(output, 'w') as w:
        for key in boundaries:
            chrom, point = key
            print(chrom, point, sep = '\t', file = w)

if __name__ == '__main__':
    for i in range(1, len(sys.argv)):
        filename = sys.argv[i]
        output = get_output(filename)
        extract_boundaries(filename, output)

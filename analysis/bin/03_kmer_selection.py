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

def main():
    filename, num, percentage = sys.argv[1:]
    num, percentage = int(num), float(percentage)
    df = pd.read_csv(filename, sep = '\t', header = 0, index_col = 'labels')
    counts = {i:(df[i] >= num).value_counts()[True]/df.shape[0] for i in df.columns}
    kmers = [k for k, v in counts.items() if v >= percentage]
    output = 'kmer_selected.txt'
    with open(output, 'w') as w:
        print (*kmers, sep = '\n', file = w)

if __name__ == '__main__':
    main()

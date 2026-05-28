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
import hdbscan
import numpy as np
import pandas as pd
from sklearn import preprocessing

def read_data(filename):
    data = pd.read_csv(filename, header = 0, sep = '\t', compression = 'gzip')
    x = data.drop(labels = 'labels', axis = 1)
    y = data['labels'].to_list()
    t = preprocessing.StandardScaler()
    x = t.fit_transform(x)
    return data, x, y

def do_hdbscan(x, y, num):
    clusterer = hdbscan.HDBSCAN(min_cluster_size = num, core_dist_n_jobs=-1)
    groups = clusterer.fit_predict(x)
    df = pd.DataFrame(data = {'labels':y, 'groups': groups})
    df.to_csv('hdbscan_result.tsv', sep = '\t', header = True, index = False)
    return clusterer

if __name__ == '__main__':
    filename, num = sys.argv[1], 5
    data, x, y = read_data(filename)
    clusterer = do_hdbscan(x, y, num)

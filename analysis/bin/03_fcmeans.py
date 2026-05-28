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
from fcmeans import FCM
from sklearn import preprocessing

def read_file(filename):
    df = pd.read_csv(filename, sep = '\t', header = 0, index_col = 0, compression = 'gzip')
    y, columns = df.index, df.columns
    t = preprocessing.StandardScaler()
    x = t.fit_transform(df)
    return x, y, columns

def fcmeans_groups(x, y, num_group):
    cls = FCM(n_clusters=num_group, m = 2, max_iter = 1000, random_state = 1332)
    cls.fit(x)
    groups = cls.predict(x)
    pros = cls.soft_predict(x)
    pros_max = pros.max(axis = 1)
    df = pd.DataFrame(data = {'labels':y, 'groups': groups, 'prob_max': pros_max})
    output = 'fcmeans_result.tsv'
    df.to_csv('fcmeans_result.tsv', sep = '\t', header = True, index = False)

def main():
    filename = sys.argv[1]
    num_group = 2
    x, y, columns = read_file(filename)
    fcmeans_groups(x, y, num_group)

if __name__ == '__main__':
    main()

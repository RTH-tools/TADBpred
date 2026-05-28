#!/usr/bin/env python3
#  Copyright 2026 Jan Gorodkin, Ying Sun
# 
#  Use of this software is governed by the Business Source License
#  included in the file licenses/BSL.txt.
# 
#  As of the Change Date specified in that file, in accordance with
#  the Business Source License, use of this software will be governed
#  by the Apache License, Version 2.0, included in the file
#  licenses/APL.txt.

import re
import sys
import gzip
import numpy as np
import pandas as pd
import xgboost as xgb

def read_reference_genome(filename):
    genomes = {}
    with gzip.open(filename, 'rt') as f:
        chrom, seq = '', ''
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

def calcualte_gc(seq, label):
    gc = seq.count('G') + seq.count('C')
    total = seq.count('A') + seq.count('T') + gc
    n = seq.count('N')
    if n/len(seq) > 0.01:
        print(f'Warning! over 1% sequence of {label} is "N"')
    return gc/total

def read_input_file(filename, genomes):
    dfs = {}
    df = pd.read_csv(filename, sep = '\t', header = None)
    df.columns = ['chrom', 'start', 'end', 'label']
    df.insert(0, 'seq', df.apply(lambda row: genomes[row['chrom']][row['start']:row['end']], axis = 1))
    df.insert(df.shape[1], 'GC', df.apply(lambda row: calcualte_gc(row['seq'], row['label']), axis = 1))
    df_GC = df[df['GC'] >= 0.42]
    df_AT = df[df['GC'] < 0.42]
    dfs = [df_GC, df_AT]
    return dfs

def read_features(model_path):
    filename = f'{model_path}/dataset/features.txt'
    df = pd.read_csv(filename, sep = '\t', header = None)
    df.columns = ['feature', 'type']
    features = df['feature'].tolist()
    kmers = df[df['type'] == 'kmer']['feature'].tolist()
    tfbs = df[df['type'] == 'TFBS']['feature'].tolist()
    repeats = df[df['type'] == 'repeat']['feature'].tolist()
    cpg = df[df['type'] == 'CPG']['feature'].tolist()
    ctcf = df[df['type'] == 'CTCF_count']['feature'].tolist()
    DnaseI = df[df['type'] == 'DnaseI_count']['feature'].tolist()
    return features, [kmers, tfbs, repeats, cpg, ctcf, DnaseI]

def read_feature_files(path):
    feature_dfs = []
    for feature in ['TFBS']:
        filename = f'{path}/features/{feature}_merged.txt'
        df = pd.read_csv(filename, sep = '\t', header = None)
        df = df[[3, 7]]
        df.columns = ['type', 'label']
        feature_dfs.append(df)
    for feature in ['repeat']:
        filename = f'{path}/features/{feature}_merged.txt'
        df = pd.read_csv(filename, sep = '\t', header = None)
        df.insert(0, 'new', df.apply(lambda row: f'{row[3]}_{row[4]}', axis = 1))
        df = df[['new', 8]]
        df.columns = ['type', 'label']
        feature_dfs.append(df)
    for feature in ['CPG']:
        filename = f'{path}/features/{feature}_merged.txt'
        df = pd.read_csv(filename, sep = '\t', header = None)
        df = df[[6]]
        df.columns = ['label']
        feature_dfs.append(df)
    for feature in ['CTCF', 'DnaseI']:
        filename = f'{path}/features/{feature}_merged.txt'
        df = pd.read_csv(filename, sep = '\t', header = None)
        df = df[[3, 4, 8]]
        if feature == 'CTCF':
            df.columns = ['count', 'score', 'label']
        else:
            df.columns = ['score', 'count', 'label']
        feature_dfs.append(df)
    return feature_dfs

def filter_feature_dfs(feature_dfs, atgc):
    filtered_feature_dfs = feature_dfs.copy()
    df_CTCF, df_DnaseI = filtered_feature_dfs[3:]
    if atgc == 'GC':
        df_CTCF = df_CTCF[(df_CTCF['count'] >= 100) & (df_CTCF['score'] >= 600)]
    else:
        df_CTCF = df_CTCF[(df_CTCF['count'] >= 90) & (df_CTCF['score'] >= 200)]
    filtered_feature_dfs[3] = df_CTCF[['label']]
    df_DnaseI = df_DnaseI[(df_DnaseI['count'] >= 50) & (df_DnaseI['score'] >= 200)]
    filtered_feature_dfs[4] = df_DnaseI[['label']]
    return filtered_feature_dfs

def reverse_complementary(sequence):
    reverse_sequence = sequence[::-1]
    complement = reverse_sequence.maketrans("ACGT", "TGCA")
    reverse_complement_sequence = reverse_sequence.translate(complement)
    return reverse_complement_sequence

def calcualte_kmer_feature(seq, kmer):
    re_kmer = reverse_complementary(kmer)
    count1 = sum(1 for _ in re.finditer(f'(?={re.escape(kmer)})', seq))
    count2 = sum(1 for _ in re.finditer(f'(?={re.escape(re_kmer)})', seq))
    count = count1 + count2
    return count

def extract_features(dfs, feature_dfs, detailed_features, features):
    matrixs = []
    kmers, tfbs, repeats, cpg, ctcf, DnaseI = detailed_features
    merged_features = kmers + tfbs + repeats + cpg + ctcf + DnaseI
    for df, atgc in zip(dfs, ['GC', 'AT']):
        one_matrix = []
        if not df.empty:
            df_tfbs, df_repeat, df_cpg, df_ctcf, df_dnasei = filter_feature_dfs(feature_dfs, atgc)
            for index, row in df.iterrows():
                seq, label = row['seq'], row['label']
                kmer_features = [calcualte_kmer_feature(seq, i) for i in kmers]
                TFBS_features = [df_tfbs[((df_tfbs['type'] == i) & (df_tfbs['label'] == label))].shape[0] for i in tfbs]
                repeat_features = [df_repeat[((df_repeat['type'] == i) & (df_repeat['label'] == label))].shape[0] for i in repeats]
                cpg_feature = [df_cpg[df_cpg['label']==label].shape[0]]
                CTCF_feature = [df_ctcf[df_ctcf['label']==label].shape[0]]
                DnaseI_feature = [df_dnasei[df_dnasei['label']==label].shape[0]]
                one_features = kmer_features + TFBS_features + repeat_features + cpg_feature + CTCF_feature + DnaseI_feature
                one_matrix.append(one_features)
        one_df_feature = pd.DataFrame(one_matrix, columns = merged_features)
        one_df_feature = one_df_feature[features]
        matrixs.append(one_df_feature)
    return matrixs

def load_models(model_path):
    models = []
    for atgc in ['GC', 'AT']:
        filename = f'{model_path}/{atgc}_model.json'
        model = xgb.XGBClassifier()
        model.load_model(filename)
        models.append(model)
    return models

def predict_new_dataset(models, matrixs):
    preds, probs = [], []
    for model, df in zip(models, matrixs):
        y_pred, y_prob = [], []
        if not df.empty:
            y_pred = model.predict(df.to_numpy())
            y_prob = model.predict_proba(df.to_numpy())[:, 1]
        preds.append(y_pred)
        probs.append(y_prob)
    return preds, probs

def merge_output(dfs, preds, probs, output_path):
    tmp = []
    for df, pred, prob in zip(dfs, preds, probs):
        df.drop(columns = ['seq'], inplace = True)
        df.insert(df.shape[1], 'boundary', pred)
        df.insert(df.shape[1], 'Prob_boundary', prob)
        tmp.append(df)
    df = pd.concat(tmp)
    output = f'{output_path}/TADBpred_result.tsv'
    df.to_csv(output, sep = '\t', header = True, index = False)

def main():
    genome_filename, input_filename, model_path, output_path = sys.argv[1:]
    genomes = read_reference_genome(genome_filename)
    dfs = read_input_file(input_filename, genomes)
    features, detailed_features = read_features(model_path)
    feature_dfs = read_feature_files(output_path)
    matrixs = extract_features(dfs, feature_dfs, detailed_features, features)
    models = load_models(model_path)
    preds, probs = predict_new_dataset(models, matrixs)
    merge_output(dfs, preds, probs, output_path)

if __name__ == '__main__':
    main()

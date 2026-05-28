#!/usr/bin/env python3
#  Copyright 2026 Jan Gorodkin, Ying Sun
#-
#  Use of this software is governed by the Business Source License
#  included in the file licenses/BSL.txt.
#-
#  As of the Change Date specified in that file, in accordance with
#  the Business Source License, use of this software will be governed
#  by the Apache License, Version 2.0, included in the file
#  licenses/APL.txt.

import sys
import numpy as np
import pandas as pd
import xgboost as xgb
from sklearn.model_selection import cross_validate
from sklearn.metrics import accuracy_score, precision_score, recall_score, roc_auc_score, roc_curve, f1_score, matthews_corrcoef, cohen_kappa_score, make_scorer

def read_features(atgc):
    path = '../../../../../independent_dataset/dataset_for_prediction/features'
    filename_kmer = f'{path}/kmer_feature.list'
    filename_repeat = f'{path}/repeat_feature.list'
    filename_element = f'{path}/element_feature.list'
    filenames = [filename_kmer, filename_repeat, filename_element]
    features = []
    for filename in filenames:
        with open(filename) as f:
            tmp = [line.rstrip() for line in f]
            features += tmp
    features.remove('CTCF')
    features.remove('DNaseI')
    if atgc == 'AT':
        features += ['CTCF_90_200', 'DNaseI_50_200']
    else:
        features += ['CTCF_100_600', 'DNaseI_50_200']
    features_all = features + ['fold', 'target']
    return features, features_all

def read_dataset(atgc, num_fold):
    filename = f'../../../../../independent_dataset/dataset_for_prediction/{atgc}_dataset.txt.gz'
    df = pd.read_csv(filename, sep = '\t', header = 0, index_col = 0, compression = 'gzip')
    features, features_all = read_features(atgc)
    df_train = df[df['fold'] != num_fold][features_all]
    df_test = df[df['fold'] == num_fold][features_all]
    groups = df_train[['fold']].reset_index()
    y_train, y_test = df_train['target'], df_test['target']
    X_train = df_train.drop(labels = ['fold', 'target'], axis = 1)
    X_test = df_test.drop(labels = ['fold', 'target'], axis = 1)
    X_train, X_test = X_train.to_numpy(), X_test.to_numpy()
    return df_train, df_test, X_train, X_test, y_train, y_test, groups

def format_paras(para):
    raw_paras = para.split('_')
    paras = {
        'objective': 'binary:logistic',
        'eval_metric': ['error', 'auc'],
        'learning_rate': float(raw_paras[0]),
        'max_depth': int(raw_paras[1]),
        'min_child_weight':  int(raw_paras[2]),
        'subsample': float(raw_paras[3]),
        'gamma': float(raw_paras[4]),
        'colsample_bytree': float(raw_paras[5]),
        'alpha': float(raw_paras[6]),
        'seed': 42}
    return paras

def get_k_fold(df, num_groups):
    kfs = []
    for i in range(num_groups):
        tmp_in = df[df['fold'] != i].index.tolist()
        tmp_out = df[df['fold'] == i].index.tolist()
        kfs.append((tmp_in, tmp_out))
    return kfs

def evaluate_performance(target, predict, prob):
    accuracy = accuracy_score(target, predict)
    precision = precision_score(target, predict)
    recall = recall_score(target, predict)
    auc = roc_auc_score(target, prob)
    f1 = f1_score(target, predict)
    mcc = matthews_corrcoef(target, predict)
    kappa = cohen_kappa_score(target, predict)
    return [auc, accuracy, precision, recall, f1, mcc, kappa]

def train_models(X_train, X_test, y_train, y_test, groups, num_fold, paras):
    group_kfold = get_k_fold(groups, num_fold)
    dtrain = xgb.DMatrix(X_train, label = y_train)
    dtest = xgb.DMatrix(X_test, label = y_test)
    cv_results = xgb.cv(paras, dtrain,
        num_boost_round = 5000,
        nfold = num_fold,
        folds = group_kfold,
        early_stopping_rounds = 50,
        verbose_eval = False)
    best_round = cv_results['test-auc-mean'].idxmax()
    cv_scores = {   'test_roc_auc': cv_results.loc[best_round, 'test-auc-mean'],
                    'test_accuracy': 1 - cv_results.loc[best_round, 'test-error-mean'] }
    model = xgb.train(paras, dtrain, num_boost_round = best_round + 1)
    y_test_prob = model.predict(dtest)
    y_test_pred = [1 if pred > 0.5 else 0 for pred in y_test_prob]
    test_scores = evaluate_performance(y_test, y_test_pred, y_test_prob)
    return cv_scores, test_scores, best_round

def print_result(cv_scores, test_scores, para, best_round):
    score_order = ['auc', 'accuracy', 'precision', 'recall', 'f1', 'mcc', 'kappa']
    name = para
    output = f'{name}.txt'
    with open(output, 'w') as w:
        print(name, file = w)
        print('cv_auc', np.mean(cv_scores['test_roc_auc']), sep = '\t', file = w)
        print('cv_acc', np.mean(cv_scores['test_accuracy']), sep = '\t', file = w)
        print('best_round', best_round, sep = '\t', file = w)
        for i, j in zip(score_order, test_scores):
            print('test', i, j, sep = '\t', file = w)

def main():
    atgc, para = sys.argv[1:]
    num_fold = 5
    score_order = ['auc', 'accuracy', 'precision', 'recall', 'f1', 'mcc', 'kappa']
    df_train, df_test, X_train, X_test, y_train, y_test, groups = read_dataset(atgc, num_fold)
    paras = format_paras(para)
    cv_scores, test_scores, best_round = train_models(X_train, X_test, y_train, y_test, groups, num_fold, paras)
    print_result(cv_scores, test_scores, para, best_round)

if __name__ == '__main__':
    main()

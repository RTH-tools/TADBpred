#!/bin/bash

#  Copyright 2026 Jan Gorodkin, Ying Sun
#
#  Use of this software is governed by the Business Source License
#  included in the file licenses/BSL.txt.
#-
#  As of the Change Date specified in that file, in accordance with
#  the Business Source License, use of this software will be governed
#  by the Apache License, Version 2.0, included in the file
#  licenses/APL.txt.

###########setting

path='/home/TAD_analysis/pipeline/Domain_Caller_create_kmer'
tool=DomainCaller #only DomainCaller and InsulationScore are acceptable
resolution=40000
length=40000
high_agreement_sample=15
high_agreement_percent=0.6
genome=/home/databases/hg38_primary_refseq.fa.gz
create_kmer=True #only False or True
cpu_for_kmer=30
kmer_num=5
kmer_percent=0.8

###########

### 0 check tool is acceptable
if [[ $tool == "DomainCaller" || $tool == "InsulationScore" ]]; then
    echo "Merging TADs for $tool"
else
    echo "Invalid tool. Only DomainCaller or InsulationScore are allowed"
    exit 1
fi

### 01 prepare clean data
if [[ $tool == 'DomainCaller' ]]; then
    path_to_input=$path/01_clean_data/TADs
else
    path_to_input=$path/01_clean_data/boundaries
fi

if [[ ! -d $path_to_input || ! $(ls -A "$path_to_input" 2>/dev/null) ]] ; then
    echo "The input folder for TADs or TAD boundaries does not exist or it is empty."
    exit 1
fi

if [[ $tool == 'DomainCaller' ]]; then
    path_to_clean_data=$path/01_clean_data/boundaries
    mkdir -p $path_to_clean_data && cd $path_to_clean_data
        script=$path/scripts/01_extract_boundaries_DomainCaller.py
        path_to_input=$path/01_clean_data/TADs
        python $script $path_to_input/*
fi

### 02 merge TAD boundaries
#merge without checking quality
path_to_first_merge=$path/02_merge_boundary/majority_before_filter
mkdir -p $path_to_first_merge && cd $path_to_first_merge
    script=$path/scripts/02_merge_boundary.py
    path_to_input=$path/01_clean_data/boundaries
    python $script $resolution ' ' $path_to_input/*

#quality control
path_to_high=$path/02_merge_boundary/high-agreement_boundaries
mkdir -p $path_to_high && cd $path_to_high
    script=$path/scripts/02_high-agreement_boundary.py
    path_to_input=$path/02_merge_boundary/majority_before_filter/step2_boundaries_after_merge.txt
    python $script $path_to_input $high_agreement_sample
    awk -v high="$high_agreement_percent" '$2 < high' $path_to_high/high-agreement_result.txt | cut -f 1 >$path_to_high/remove_by_high_agreement_sample.list
    find $path_to_high/remove_by_high_agreement_sample.list -type f -empty -exec rm {} +

#remove abnormal sample
remove_list=$path/02_merge_boundary/high-agreement_boundaries/remove_by_high_agreement_sample.list
if [[ -f "$remove_list" ]]; then
    path_to_second_merge=$path/02_merge_boundary/majority_after_filter
    mkdir -p $path_to_second_merge && cd $path_to_second_merge
        script=$path/scripts/02_merge_boundary.py
        path_to_input=$path/01_clean_data/boundaries
        python $script $resolution $remove_list $path_to_input/*
    path_to_merge=$path/02_merge_boundary/boundaries_after_merging
    mkdir -p $path_to_merge && cd $path_to_merge
        ln -s $path_to_second_merge/* ./
else
    path_to_first_merge=$path/02_merge_boundary/majority_before_filter
    path_to_merge=$path/02_merge_boundary/boundaries_after_merging
    mkdir -p $path_to_merge && cd $path_to_merge
        ln -s $path_to_first_merge/* ./
fi

#obtain_TAD_boundary_dataset
path_to_output=$path/02_merge_boundary/TADs_dataset
mkdir -p $path_to_output && cd $path_to_output
    path_to_merge=$path/02_merge_boundary/boundaries_after_merging
    cut -f 1,2 $path_to_merge/step2_boundaries_after_merge.txt >TADs_boundary.txt
    if [[ $tool == 'DomainCaller' ]]; then
        script=$path/scripts/02_TADs_dataset_DomainCaller.py
        python $script $genome $length
    else
        script=$path/scripts/02_TADs_dataset_InsulationScore.py
        python $script $genome $length $resolution
    fi

### 03 check sequence_content
#create kmer dataset
if [[ $create_kmer == 'True' ]]; then
    #obtain top_kmers
    path_to_out=$path/03_kmer/create_kmer_list
    mkdir -p $path_to_out && cd $path_to_out
        for k in $(seq 1 4); do
            script=$path/scripts/03_create_kmer_1_to_4.py
            python $script $k
        done
        path_to_seq=$path/02_merge_boundary/TADs_dataset/sequence.fasta
        for k in $(seq 5 20); do
            path_to_one_kmer=$path_to_out/${k}mer/raw
            mkdir -p $path_to_one_kmer && cd $path_to_one_kmer
                jellyfish count --disk -m $k -t $cpu_for_kmer -s 100M $path_to_seq -o sequence.js
                jellyfish dump -c -t sequence.js -o sequence_result.txt
                sort -k2nr sequence_result.txt >sequence_result.sorted
                cd ..
                script=$path/scripts/03_create_kmer_5_to_20.py
                python $script
        done

    #create raw kmer dataset
    path_to_out=$path/03_kmer/kmer_raw_data
    mkdir -p $path_to_out && cd $path_to_out
        path_to_kmer_list=$path/03_kmer/create_kmer_list
        path_to_input_seq=$path/02_merge_boundary/TADs_dataset/sequence.fasta
        script=$path/scripts/03_kmer_extraction_known_list.py
        parallel -j $cpu_for_kmer python $script $path_to_input_seq $path_to_kmer_list/{}mer/kmer.list tmp{}.tsv.gz ::: {1..20}
        script=$path/scripts/03_kmer_extraction_known_list_merge.py
        python $script
        rm -f tmp*

    #kmer selection
    path_to_kmer_list=$path/03_kmer/feature_selection
    mkdir -p $path_to_kmer_list && cd $path_to_kmer_list
        path_to_kmer_data=$path/03_kmer/kmer_raw_data/dataset_kmer.tsv.gz
        script=$path/scripts/03_kmer_selection.py
        python $script $path_to_kmer_data $kmer_num $kmer_percent
else
    path_to_kmer_list=$path/data/
fi

#extract kmer
cd $path_to_kmer_list
    split -d -l $(($(wc -l < $path_to_kmer_list/kmer_selected.txt) / $cpu_for_kmer + 1)) $path_to_kmer_list/kmer_selected.txt tmp
path_to_out=$path/03_kmer/kmer_dataset
mkdir -p $path_to_out && cd $path_to_out
    path_to_input_seq=$path/02_merge_boundary/TADs_dataset/sequence.fasta
    script=$path/scripts/03_kmer_extraction_known_list.py
    num=$((cpu_for_kmer - 1))
    parallel -j $cpu_for_kmer python $script $path_to_input_seq $path_to_kmer_list/tmp{} tmp{}.tsv.gz ::: $(seq -f "%02g" 0 $num)
    script=$path/scripts/03_kmer_extraction_known_list_merge.py
    python $script
    rm -f tmp*

#remove outliers
path_to_outlier=$path/03_kmer/outliers
mkdir -p $path_to_outlier && cd $path_to_outlier
    path_to_input=$path/03_kmer/kmer_dataset/dataset_kmer.tsv.gz
    script=$path/scripts/03_find_outliers.py
    python $script $path_to_input
    n=`cut -f 2 hdbscan_result.tsv |sort |uniq -c |sort -nr |head -n 1 | awk '{print $NF}'`
    grep -vP "\t${n}$" hdbscan_result.tsv |grep -v 'labels'|cut -f 1 >outliers.txt

#dataset_without_outliers
path_to_output=$path/03_kmer/TAD_boundary_without_outliers
mkdir -p $path_to_output && cd $path_to_output
    path_to_outlier=$path/03_kmer/outliers/outliers.txt
    path_to_tad=$path/02_merge_boundary/TADs_dataset/TADs_positive_dataset.txt
    path_to_kmer=$path/03_kmer/kmer_dataset/dataset_kmer.tsv.gz
    script=$path/scripts/03_filter_outliers.py
    python $script $path_to_outlier $path_to_tad $path_to_kmer

#fcmeans
path_to_output=$path/03_kmer/fcmeans
mkdir -p $path_to_output && cd $path_to_output
    path_to_input=$path/03_kmer/TAD_boundary_without_outliers/dataset_kmer.tsv.gz
    script=$path/scripts/03_fcmeans.py
    python $script $path_to_input

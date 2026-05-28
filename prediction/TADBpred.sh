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

path=`pwd`

#obtain files
input=$path/example/input.bed
TFBS=$path/dataset/TFBS.txt
CPG=$path/dataset/CPG_island.txt
CTCF=$path/dataset/CTCF_count.txt
DnaseI=$path/dataset/DnaseI_count.txt
repeat=$path/dataset/repeat.txt
reference=$path/dataset/hg38.fa.gz
output=$path/example/results
mkdir -p $output

#obtain_genomic_element_and_repeats
folder=$output/features
mkdir -p $folder
files=($TFBS $CPG $CTCF $DnaseI $repeat)
types=('TFBS' 'CPG' 'CTCF' 'DnaseI' 'repeat')
for i in "${!files[@]}"; do
    filename=${files[$i]}
    filetype=${types[$i]}
    bedtools intersect -a $filename -b $input -f 0.5 -wa -wb >$folder/${filetype}_merged.txt
done

#predict
python3 $path/model_predict.py $reference $input $path $output

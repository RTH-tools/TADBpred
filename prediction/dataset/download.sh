#!/bin/bash

wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz
wget -c http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz
wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeRegDnaseClustered.txt.gz
wget -c http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
wget -c http://hgdownload.soe.ucsc.edu/goldenPath/hg38/encRegTfbsClustered/encRegTfbsClusteredWithCells.hg38.bed.gz

mv GRCh38.primary_assembly.genome.fa.gz hg38.fa.gz
zcat cpgIslandExt.txt.gz | cut -f 2-4 >CPG_island.txt
zcat wgEncodeRegDnaseClustered.txt.gz | cut -f 2-4,6,7 >DnaseI_count.txt
zcat rmsk.txt.gz | cut -f 6-8,12,13 >repeat.txt
zcat encRegTfbsClusteredWithCells.hg38.bed.gz | cut -f 1-4 >TFBS.txt
zcat encRegTfbsClusteredWithCells.hg38.bed.gz | grep 'CTCF' | awk -F'\t' '{n=split($6,a,","); print $1,$2,$3,n,$5}' OFS='\t' >CTCF_count.txt

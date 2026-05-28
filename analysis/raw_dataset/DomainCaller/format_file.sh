for file in `ls ../DomainCaller_download_from_3D_Genome_Browser`
do
    grep -v '^24' ../DomainCaller_download_from_3D_Genome_Browser/$file >$file
done

for file in `cat remove.list`
do
    rm -f $file
done

for file in `ls *.domains`
do
    sed 's/^/chr/g' $file >$file.txt
    rm -f $file
done

for file in `ls *.txt`
do
    sed -i 's/chr23/chrX/g' $file
done

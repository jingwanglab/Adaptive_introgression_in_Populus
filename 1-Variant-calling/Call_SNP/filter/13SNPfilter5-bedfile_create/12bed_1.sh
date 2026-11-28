#!/bin/bash
set -e
BEDTOOLS="/data/apps/bedtools/bedtools-2.26.0/bin"
BED_dir="/w/00/g/g00/sangyupeng/pda/reference/bed"
infile="/w/00/g/g00/sangyupeng/pda/reference/true_bed/re.fa"
sh="/w/00/u/user201/17bed_1.sh"
for bed in $BED_dir/*.bed
do
	temp=${bed##*/}
	chr=${temp%.*}
	echo "cd /w/00/g/g00/sangyupeng/pda/reference/true_bed/;$BEDTOOLS/bedtools getfasta -fi $infile -bed $bed > $chr.Mask_100_0.5.fa" >> $sh
done

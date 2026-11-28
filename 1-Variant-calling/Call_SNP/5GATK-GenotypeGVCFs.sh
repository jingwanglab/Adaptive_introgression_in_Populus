#!/bin/bash
set -e
INDIR="/w/00/g/g00/sangyupeng/pda/combinegvcf/delect"
OUTDIR="/w/00/g/g00/sangyupeng/pda/GATK_vcf"
bed_dir="/w/00/g/g00/sangyupeng/pda/reference/bed"
reference="/w/00/g/g00/sangyupeng/pda/reference/re.fasta"
JAVA="/data/apps/jdk/jdk1.8.0_131/bin"
GATK="/data/apps/gatk/gatk-4.1.7.0"
for bed in $bed_dir/*
do
	temp=${bed##*/}
	chr=${temp%.*}
	inputfile=${temp%.*}.410.g.recode.vcf.gz
	outputfile=${temp%.*}.410.vcf.gz
	echo "cd $OUTDIR;source ~/.bashrc;$GATK/gatk --java-options \"-Xmx36g\" GenotypeGVCFs -R $reference -L $bed -V $INDIR/$inputfile -O $outputfile --heterozygosity 0.01 -all-sites --indel-heterozygosity 0.0025 --allow-old-rms-mapping-quality-annotation-data" >> genotype.sh		
done

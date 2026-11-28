# Adaptive_introgression_in_Populus

Scripts for Sang et al (2026) Adaptive introgression promotes forest trees to adapt to rapid climate change，submitted

######################
1-Variant-calling

Call_SNP

(1) 1trimmomatic.sh - Script to use Trimmomatic to filter raw reads.

(2) 2bwa&picard.sh – Script to use BWA to map reads to reference genome, use SAMtools to sort the alignment results and use Picard to mark PCR duplicate.

(3) 3GATK-HaplotypeCaller.sh,4GATK-Combinegvcf.sh and 5GATK-GenotypeGVCFs.sh - Scripts to use GATK to perform SNP and Indel calling.

(4) 6summary-mapping_ratio.sh – Scripts to summary statistics of whole genome re-sequencing data.

(5) filter – Scripts to performe multiple filtering steps to only retain high-quality SNPs for downstream analysis.

(6) filter/13SNPfilter5-bedfile_create - Script to use SNPable to mask the genome.

Call_indel

(1) 1seperate-Indel.sh - Script to use Vcftools to separate Indel from raw vcf-format files.

(2) filter - Scripts to performe multiple filtering steps to only retain high-quality Indels for downstream analysis.

######################
2-Population_genetics

(1) 1structure.sh - Script to perform structure analyses.

(2) 2pca.txt - Script to visualization PCA results.

(3) 3singleton.txt - Script to visualization singleton SNPs results.

(4) 4TajimaD.txt - Script to calculate and visualization Tajima’s D of each group.

(5) 5LD_decay.txt - Script to estimate and compare the pattern of LD among different groups.

(6) 6pi_dxy.txt - Script to perform genetic diversity and differention analyses.

(7) 7EEMS - Script to perform EEMS analyses.

(8) 8fastsimicol2 – Models used in fastsimicol2.

(9) 9phlash.py – Script to inferred population size history.

######################
3-adaptative_introgression

introgression

(1) 1twisst.txt - Script to estimated topology weights across the genome.

(2) 2fd.txt - Script to identify specific candidate introgressed genomic regions between P. rotundifolia and P. davidiana-S

(3) 3SAI.txt - Script to compute supplementary introgression statistics ( Danc, DD and D+). 

(4) 4XP-EHH.txt - Script to calculate extended haplotype homozygosity  of P. davidiana-S versus P. davidiana-N.

(5) 5recombination_rate.txt - Script to calculate recombination rates across the genome of P. davidiana-S. 
 
local_adaptation

(1) 1lfmm2.txt - Script to perform LFMM2 analyses.

(2) 2gemma.txt - Script to perform GEMMA analyses.

(3) 3RDA.txt - Script to perform RDA analyses.

(4) 4beagle_eff.sh - Script to annote the vcf-format file.

######################
4-prediction

genenomic_offst

(1) 1local_reverse.R - Script to calculate local and reverse offset.

(2) 2local_summary_plot_ave.txt - Script to visualization local offset(ave of 3 climate models).

(3) 3reverse_summary_plot_ave.txt - Script to visualization reverse offset(ave of 3 climate models).

(4) 4forward.sh - Script to calculate forward offset.

(5) 5forward_summary_plot_ave.txt - Script to visualization forward offset(ave of 3 climate models).

(6) 6GF-RGB.txt - Script to assess the metrics of forward, reverse and local genetic offset. 

(7) 7genetic_gap.R - Script to calculate and visualization genetic gap.

(8) 8Allele_shift.txt - Script to predict the allele frequency change of Adaptive-Introgressed variants in Admixed populations.

(9) 9partial_Sepearman.R - Script to perform partial Spearman’s correlation tests. 

SDMs

(1) 1run_biomod2_ensemble.txt - Script to perform SDMs.

(2) 2plot_SDMs.txt - Script to visualization SDMs.

niche_PCA

(1) 1niche_pca.txt - Script to perform and visualization niche PCA, and calculate Schoener’ s D metric among genetic groups.

forward_shift

(1) 1plot_FS.R - Script to summary and visualise the niche shift predicted by forward offset.



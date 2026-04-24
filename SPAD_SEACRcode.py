#Downsampling based on scaling factor 
#scaling factor = total UniqueFragNum (Sample)/UniqueFragNum (IgG)  
#UniqueFragNum stored in alignDupSummary
java -jar picard.jar DownsampleSam I=input.bam O=downsampled.bam P=scaling_factor

#Converting bam to bigwig 
bamCompare -b1 treatment.bam -b2 control.bam -o log2ratio.bw

##Dividng each chromosome into 100kb size bins
bedtools makewindows -w 100000 -g hg38.chrom.sizes.txt > hg38.chrom.sizes_100kb.bed

##converting bigwig to bedgraph format
bigWigToBedGraph log2ratio.bw log2ratio.bedgraph

##Deleting lines listing "chrEBV" since this is not included in the human genome. Should not affect other chromosomes. 
grep -v "chrEBV" log2ratio.bedgraph > log2ratio.clean.bedgraph

##Sorting the lines to match the chromosome order in the genome file
bedtools sort -i .log2ratio.clean.bedgraph -g hg38.chrom.sizes.txt > log2ratio.sort.bedgraph

##Calculating the average score of the bedgraph across 100kb bins, as defined by the hg38.chrom.sizes_100kb.bed file from earlier
bedtools map -a hg38.chrom.sizes_100kb.bed -b log2ratio.sort.bedgraph -c 4 -o mean -g hg38.chrom.sizes.txt > log2ratio.sort.100kb.bedgraph

##running SEACR in "non" and "stringent" mode with 
bash SEACR_1.3.sh log2ratio.sort.100kb.bedgraph 0.25 non stringent log2ratio.sort.100kb.SEACR

#remove blacklisted regions (ENCFF356LFX_blacklist.bed)
bedtools subtract -a log2ratio.sort.100kb.SEACR.stringent.bed -b ENCFF356LFX_blacklist.bed > log2ratio.sort.100kb.SEACR.stringent.clean.bed 
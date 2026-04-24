library(dplyr)
library(stringr)

#Scaling factor calculation based on sequencing depth - based on R code from Henikoff Lab: https://www.protocols.io/view/cut-amp-tag-data-processing-and-analysis-tutorial-e6nvw93x7gmk/v1?step=12.2

## Path to the alignment summary before and after removing duplicates.
projPath = "/path/to/project/folder"
sampleList = c(“sample”,”list”)
 
#Collect the alignment results from the bowtie2 alignment summary files
alignResult = c()
for (hist in sampleList){
alignRes = read.table(paste0(projPath, "/alignment/bam/bowtie2_summary/", hist, "_hg38.txt"), header = FALSE, fill = TRUE);
alignRate = substr(alignRes$V1[6], 1, nchar(as.character(alignRes$V1[6]))-1);
alignResult = data.frame(Histone=hist,SequencingDepth = alignRes$V1[1] %>% as.character %>% as.numeric,MappedFragNum_hg38 = alignRes$V1[4] %>% as.character %>% as.numeric + alignRes$V1[5] %>% as.character %>% as.numeric,AlignmentRate_hg38 = alignRate %>% as.numeric) %>% rbind(alignResult,.)}
 
## Summarize the duplication information from the picard summary outputs.
dupResult = c()
for(hist in sampleList){
dupRes = read.table(paste0(projPath, "/alignment/bam/removeDuplicate/picard_summary/", hist, "_picard.dupMark.txt"), header = TRUE, fill = TRUE);
dupResult = data.frame(Histone = hist, MappedFragNum_hg38 = dupRes$READ_PAIRS_EXAMINED[1] %>% as.character %>% as.numeric, DuplicationRate = dupRes$PERCENT_DUPLICATION[1] %>% as.character %>% as.numeric * 100, EstimatedLibrarySize = dupRes$ESTIMATED_LIBRARY_SIZE[1] %>% as.character %>% as.numeric) %>% mutate(UniqueFragNum = MappedFragNum_hg38 * (1-DuplicationRate/100))  %>% rbind(dupResult, .)
}

alignDupSummary = left_join(alignResult, dupResult, by = c("Histone","MappedFragNum_hg38")) %>% mutate(AlignmentRate_hg38 = paste0(AlignmentRate_hg38, "%"),DuplicationRate = paste0(DuplicationRate, "%"))
##Optional
write.table(alignDupSummary,”/path/to/the/output”,sep="\t",row.names=F,col.names=T,quote=F)
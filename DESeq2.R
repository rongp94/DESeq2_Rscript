library(DESeq2)
library(ggplot2)

#Add file path to directory that contains the raw counts
setwd("/Users/****/****/****/count_files")

RNAseq_count <- read.table("counts.txt",header = TRUE, row.names = 1,sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

#print("Removing unnecessary columns")
#RNAseq_count[,c("Chr","Start","End","Strand","Length")]<-NULL
#print("Remaining columns")
#Column names for each sample column in the .txt file containing raw counts
colnames(RNAseq_count) = c("Sample1_Rep1", "Sample1_Rep2", "Sample1_Rep3", "*Sample2_Rep1", "Sample2_Rep2", "Sample2_Rep3")

# Remove all gene which has 0 value in all sample
all <- apply(RNAseq_count, 1, function(x) all(x==0) )
newdata <- RNAseq_count[!all,]
write.csv(newdata, file = "count_0_filter.csv")
head (newdata)

# remove uninformative genes keep only genes that are expressed in at least 50 count in 2 samples
dat <- newdata[rowSums(newdata > 50) >= 2,]

RNAseq_count <- as.matrix(dat)

#Assign condition for the samples
header_names <- c("control", "control", "control", "test", "test", "test")

condition <-  factor(c(rep("control", 3), rep("test", 3)))


#Meta-data about the columns in the counts file
coldata <- data.frame(row.names = colnames(RNAseq_count), condition)
head(RNAseq_count)

#Creating the DESeq2 object
dds <- DESeqDataSetFromMatrix(countData = RNAseq_count, colData = coldata,design =  ~ condition)

#Run DESeq pipeline
dds <- DESeq(dds)

# Regularized log transformation for clustering/heatmaps, etc
#https://groups.google.com/forum/#!topic/kallisto-sleuth-users/XrGXXWTUxsU
rld <- rlog(dds)

#PCA analysis
#https://www.slideshare.net/joachimjacob/rnaseq-for-de-analysis-extracting-counts-and-qc-part-4
plotPCA(rld, intgroup = "condition")
z <- plotPCA(rld)
z + geom_label(aes(label = header_names))

#Get differential expression results
##In the contrast, mention whichever pairwise comparison is required.
##Condition FIRST and Control second
test_control <- results(dds, contrast = c("condition", "test", "control")) 

# Write results to a file
test_control <- test_control[order(test_control$padj),]

# Merge with normalized count data
test_control_data <- merge(as.data.frame(test_control), as.data.frame(counts(dds, normalized=TRUE)), by="row.names", sort=FALSE)

# Write results
write.table(test_control, file = "test_control_data.tsv",  sep = '\t',  quote = FALSE,  row.names = TRUE)

# R version 4.5.0 (2025-04-11) -- "How About a Twenty-Six"

setwd("/K/vSpeciateDB/dadaprimary")

# Load packages
.cran_packages <-  c("ggplot2", "gridExtra", "foreach", "doParallel", "iterators", "parallel", "phangorn")
.bioc_packages <- c("dada2", "msa", "phyloseq", "DECIPHER")
sapply(c(.cran_packages, .bioc_packages), require, character.only = TRUE)

library("rmarkdown")
library("cluster")
library("igraph")
library("markovchain")
library("RColorBrewer")
library("gridExtra")
library("decontam")

## Print out session information to capture software versions
sessionInfo()

# R version 4.5.0 (2025-04-11)
# Platform: x86_64-pc-linux-gnu
# Running under: Ubuntu 24.04.2 LTS
# 
# Matrix products: default
# BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
# LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0
# 
# locale:
#   [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C               LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
# [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8    LC_PAPER=en_US.UTF-8       LC_NAME=C                 
# [9] LC_ADDRESS=C               LC_TELEPHONE=C             LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
# 
# time zone: America/Chicago
# tzcode source: system (glibc)
# 
# attached base packages:
#   [1] stats4    parallel  stats     graphics  grDevices utils     datasets  methods   base     
# 
# other attached packages:
#   [1] decontam_1.28.0     RColorBrewer_1.1-3  markovchain_0.10.0  Matrix_1.7-3        igraph_2.1.4        cluster_2.1.8.1    
# [7] rmarkdown_2.29      DECIPHER_3.4.0      phyloseq_1.52.0     msa_1.40.0          Biostrings_2.76.0   GenomeInfoDb_1.44.0
# [13] XVector_0.48.0      IRanges_2.42.0      S4Vectors_0.46.0    BiocGenerics_0.54.0 generics_0.1.4      dada2_1.36.0       
# [19] Rcpp_1.0.14         phangorn_2.12.1     ape_5.8-1           doParallel_1.0.17   iterators_1.0.14    foreach_1.5.2      
# [25] gridExtra_2.3       ggplot2_3.5.2      
# 
# loaded via a namespace (and not attached):
#   [1] DBI_1.2.3                   bitops_1.0-9                deldir_2.0-4                permute_0.9-7              
# [5] rlang_1.1.6                 magrittr_2.0.3              ade4_1.7-23                 matrixStats_1.5.0          
# [9] compiler_4.5.0              mgcv_1.9-1                  png_0.1-8                   vctrs_0.6.5                
# [13] reshape2_1.4.4              quadprog_1.5-8              stringr_1.5.1               pwalign_1.4.0              
# [17] pkgconfig_2.0.3             crayon_1.5.3                fastmap_1.2.0               labeling_0.4.3             
# [21] Rsamtools_2.24.0            UCSC.utils_1.4.0            xfun_0.52                   jsonlite_2.0.0             
# [25] biomformat_1.36.0           rhdf5filters_1.20.0         DelayedArray_0.34.1         Rhdf5lib_1.30.0            
# [29] BiocParallel_1.42.0         jpeg_0.1-11                 R6_2.6.1                    stringi_1.8.7              
# [33] GenomicRanges_1.60.0        SummarizedExperiment_1.38.1 knitr_1.50                  splines_4.5.0              
# [37] tidyselect_1.2.1            abind_1.4-8                 vegan_2.6-10                codetools_0.2-20           
# [41] hwriter_1.3.2.1             lattice_0.22-5              tibble_3.2.1                plyr_1.8.9                 
# [45] Biobase_2.68.0              withr_3.0.2                 ShortRead_1.66.0            evaluate_1.0.3             
# [49] survival_3.8-3              RcppParallel_5.1.10         pillar_1.10.2               BiocManager_1.30.25        
# [53] MatrixGenerics_1.20.0       scales_1.4.0                glue_1.8.0                  tools_4.5.0                
# [57] interp_1.1-6                data.table_1.17.2           GenomicAlignments_1.44.0    fastmatch_1.1-6            
# [61] rhdf5_2.52.0                grid_4.5.0                  latticeExtra_0.6-30         nlme_3.1-168               
# [65] GenomeInfoDbData_1.2.14     cli_3.6.5                   expm_1.0-0                  S4Arrays_1.8.0             
# [69] dplyr_1.1.4                 gtable_0.3.6                digest_0.6.37               SparseArray_1.8.0          
# [73] farver_2.1.2                htmltools_0.5.8.1           multtest_2.64.0             lifecycle_1.0.4            
# [77] httr_1.4.7                  MASS_7.3-65   

# Multithread
cl<-makeCluster(36, outfile="dada2.log")
registerDoParallel(cl)

set.seed(1333)

path = getwd()

#------------------------------
# Filtering and Trimming
#------------------------------
raw = file.path(path, "raw")

fnFs <- sort(list.files(raw, pattern="_R1_001.fastq", full.names=TRUE)) # Just the forward read files
fnRs <- sort(list.files(raw, pattern="_R2_001.fastq", full.names=TRUE)) # Just the reverse read files
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

# Examine quality profiles of forward and reverse reads
plotpath <- file.path(path, "raw_quality_plots/")
dir.create(plotpath)
forplotpath <- file.path(plotpath, "forward/")
revplotpath <- file.path(plotpath, "reverse/")
dir.create(forplotpath)
dir.create(revplotpath)

for(d in 1:length(fnFs)) {
  ffile <- paste0(forplotpath,basename(fnFs[d]),".png")
  png(filename=ffile, width= 1000, height= 1000, res= 200 )
  print(plotQualityProfile(fnFs[d]))
  dev.off()
  rfile <- paste0(revplotpath,basename(fnRs[d]),".png")
  png(filename=rfile, width= 1000, height= 1000, res= 200 )
  print(plotQualityProfile(fnRs[d]))
  dev.off()
}

# Filtering
filtpath <- file.path(path, "filtered")
dir.create(filtpath)

filtFs <- file.path(filtpath, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filtpath, paste0(sample.names, "_R_filt.fastq.gz"))
fout <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(250,250), trimLeft=c(20,20),
                      verbose=TRUE, maxEE=c(2,2), multithread=TRUE)
fout # Check on the filtering

# Examine quality profiles of filtered reads to make sure filtering parameters were set at good points
fplotpath <- file.path(path, "filtered_quality_plots/")
dir.create(fplotpath)
filtfnFs <- sort(list.files(filtpath, pattern="_F_filt.fastq.gz", full.names=TRUE)) # Just the forward read files
filtfnRs <- sort(list.files(filtpath, pattern="_R_filt.fastq.gz", full.names=TRUE)) # Just the forward read files
forfiltplotpath <- file.path(fplotpath, "forward/")
revfiltplotpath <- file.path(fplotpath, "reverse/")
dir.create(forfiltplotpath)
dir.create(revfiltplotpath)

for(d in 1:length(filtfnFs)) {
    filtffile <- paste0(forfiltplotpath,basename(filtfnFs[d]),".png")
    png(filename=filtffile, width= 1000, height= 1000, res= 200 )
    print(plotQualityProfile(filtfnFs[d]))
    dev.off()
    filtrfile <- paste0(revfiltplotpath,basename(filtfnRs[d]),".png")
    png(filename=filtrfile, width= 1000, height= 1000, res= 200 )
    print(plotQualityProfile(filtfnRs[d]))
    dev.off()
}

# Learn the Errors
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)

# Plot Errors
png("plotErrors_F.png")
plotErrors(errF, nominalQ=TRUE)
dev.off()
png("plotErrors_R.png")
plotErrors(errR, nominalQ=TRUE)
dev.off()

# Sample inference and merger of paired-end reads
names(filtFs) <- sample.names
names(filtRs) <- sample.names

cat("\tInferring forward", "\n")
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
cat("\tInferring reverse", "\n")
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
cat("\tMerging reads", "\n")
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
save.image(".RData")

# Build the sequence table
seqtab <- makeSequenceTable(mergers)
cat("\tThere are", dim(seqtab)[[2]], "sequence variants across the", dim(seqtab)[[1]], "samples.\n")
#	There are 8495 sequence variants across the 443 samples.
table(nchar(getSequences(seqtab)))

# Upon inspecting the sequence table we find some outlier sequences
# We will remove the outliers
seqtab.filt <- seqtab[, nchar(colnames(seqtab)) %in% seq(248,257)]
table(nchar(getSequences(seqtab.filt)))

# Now let's get rid of chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab.filt, method="consensus", multithread=TRUE, verbose=TRUE)
# Identified 2100 bimeras out of 8137 input sequences.

write.csv(seqtab.nochim, file = "seqtab.nochim.csv")
saveRDS(seqtab.nochim, "seqtab.nochim.rds")

# Let's print out some stats from Bimera removal
remainseqs <- sum(seqtab.nochim)/sum(seqtab.filt)
removedseqs <- 1 - remainseqs
cat("\tThere were ", sum(seqtab.filt), " total sequences.\n")
cat("\t", 100 * removedseqs, "% of the sequences were bimeric.\n")
cat("\t", sum(seqtab.nochim), " of them remain after bimera removal (", 100*remainseqs, "%).\n")
#	There were 8556432 total sequences.
#	5.993409 % of the sequences were bimeric.
#	8043610 of them remain after bimera removal ( 94.00659 %).

# Track progress of reads through the filtering steps
getN <- function(x) sum(getUniques(x))
track <- cbind(fout, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
options(max.print=1000000)
write.csv(track, file="track.csv")

# Classify taxonomy using speciateIT
# Create the input file needed by speciateIT
sink("asvs.fasta")
for (seqf in colnames(seqtab.nochim))
{
  cat(">",seqf,"\n",seqf,"\n", sep="")
}
sink()

# On command line, run this:
# classify -d /speciateIT/vSpeciateDB_models/vSpeciateIT_V4V4/ -i asvs.fasta -o SITout
# cp SITout/MC_order7_results.txt taxclass.csv
# vi taxclass.csv
# Insert top line (shift-O): ASV  GSN PP  nDecisions

taxaMC = as.matrix(read.csv("vSpeciateDB/dadaprimary/taxclass.csv", sep="\t"))


taxaplussilva <- read.csv(file ="vSpeciateDB/dadaprimary/taxaplussilva.csv", row.names = 1 ) %>% as.matrix()

## Import the mapping file
map <- import_qiime_sample_data("vSpeciateDB/dadaprimary/mapping.txt")

## Check levels of each name in mapping to ensure no typos
for (i in 1:length(table(map[,1])))
{
  if (table(map[,1])[i] > 1)
  {
    print("WARNING Duplicated SampleID found:")
    print(table(map[,1])[i])
  }
}

## List the mapping column headers and values
for (i in 1:length(names(map)))
{
  print(names(map)[i])
  print (table(map[,i]))
}

## List the mapping column headers
for (i in 1:length(names(map)))
{
  print(names(map)[i])
}

## Create the initial phyloseq object
pssilva <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE), tax_table(taxaplussilva), sample_data(map))
pssilva
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 6037 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 10 sample variables ]
# tax_table()   Taxonomy Table:    [ 6037 taxa by 7 taxonomic ranks ]

# Now lets add GSN from taxaMC
library("hash")
h <- hash(taxaMC[,1], taxaMC[,2]) # Create the hash from taxaMC for ASV lookups

ttg <- as.data.frame(tax_table(pssilva))
for(i in 1:length(ttg$Species))
{
  ttg$GSN[i] <- h[[rownames(tax_table(pssilva))[i]]]
}

tax_table(pssilva) <- tax_table(as.matrix(ttg))





# Prevalence Filter (Remove OTUs that appear in only 1 sample)
pssilvaprev = filter_taxa(pssilva, function(x) sum(x > 0) > 1, TRUE)
pssilvaprev
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 1084 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 10 sample variables ]
# tax_table()   Taxonomy Table:    [ 1084 taxa by 8 taxonomic ranks ]
# This filter removed all otus that only appeared in 1 sample

# Abundance Filter (Remove OTUs at less than 0.01 percent of reads)
fractionthreshold = 0.0001
remainingreads = sum(taxa_sums(pssilvaprev))
readsthreshold = fractionthreshold * remainingreads
pssilvafiltered = filter_taxa(pssilvaprev, function(x) sum(x) > readsthreshold, TRUE)
pssilvafiltered
# otu_table()   OTU Table:         [ 200 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 10 sample variables ]
# tax_table()   Taxonomy Table:    [ 200 taxa by 8 taxonomic ranks ]
# This filter removed all remaining otus that were less than 0.01% of reads

## Curate some species and Add GS column to the tax_table
# This can be used to get a file of sequence variants to blast offline
for (i in 1:dim(tax_table(pssilvafiltered))[1])
{
  print(paste(i,": G_",tax_table(pssilvafiltered)[i,6]," S_",tax_table(pssilvafiltered)[i,7]," GSN_",tax_table(pssilvafiltered)[i,8]))
}

# Tax Glom to GSN level to merge all ASVs that are assigned the same GSN
pssilvafilteredglomspecies = tax_glom(pssilvafiltered, taxrank="GSN", NArm=FALSE)
ttg <- as.data.frame(tax_table(pssilvafilteredglomspecies))

for(i in 1:length(ttg$Species)) {print(paste(i,": G_",ttg$Genus[i]," S_",ttg$Species[i]," GSN_",ttg$GSN[i]))}

pssilvafilteredglomspecies
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 169 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 10 sample variables ]
# tax_table()   Taxonomy Table:    [ 169 taxa by 8 taxonomic ranks ]

psvo <- pssilvafilteredglomspecies

# Do Valencia CSTs here
OTU = as(otu_table(psvo), "matrix")
OTUdf = as.data.frame(OTU)
taxlist = list()
for (i in 1:length(tax_table(psvo)[,8]))
{
  taxlist[i] = tax_table(psvo)[i,8]
}

colnames(OTUdf) = taxlist
write.csv(OTUdf, "otu_table_for_valencia.csv")


sample_sums(psvo)



# Build a phylogenetic tree
seqs <- getSequences(otu_table(psvo))
names(seqs) <- seqs # This propagates to the tip labels of the tree
alignment <- AlignSeqs(DNAStringSet(seqs), anchor=NA)
phang.align <- phyDat(as(alignment, "matrix"), type="DNA")
dm <- dist.ml(phang.align)
treeNJ <- NJ(dm) # Note, tip order != sequence order
fit = pml(treeNJ, data=phang.align)
fitGTR <- update(fit, k=4, inv=0.2)
fitGTR <- optim.pml(fitGTR, model="GTR", optInv=TRUE, optGamma=TRUE,
                    rearrangement = "stochastic", control = pml.control(trace = 0))

pswt = merge_phyloseq(psvo, phy_tree(fitGTR$tree))
pswt = psvo
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 169 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 13 sample variables ]
# tax_table()   Taxonomy Table:    [ 169 taxa by 8 taxonomic ranks ]
# phy_tree()    Phylogenetic Tree: [ 169 tips and 167 internal nodes ]

# Transform to relative abundance
library(tidyr)
tax_table(pswt) <- tax_table(pswt) %>%
  as.data.frame() %>% 
  mutate(Phylum = GSN) %>% 
  as.matrix()

TOPN=169          
### Glomming read to species level, renamed speciate IT classification 
pswt_gsn_glom <- tax_glom(pswt, taxrank = "Phylum")

taxa.order <- names(sort(taxa_sums(pswt_gsn_glom)))
pswt_gsn_glom <- prune_taxa(names(sort(taxa_sums(pswt_gsn_glom), T))[1:TOPN], pswt_gsn_glom)

pswt_gsn_glom_rel <- transform_sample_counts(pswt_gsn_glom, function(OTU) OTU/sum(OTU))

test_wide_glom <-pswt_gsn_glom_rel %>% psmelt() %>% select(-c(Kingdom, OTU)) %>% 
  pivot_wider(names_from = "Phylum", values_from = "Abundance") 

write.csv(test_wide_glom, file = "./K_speciateIT_abundance.csv") 


taxa.order <- names(sort(taxa_sums(psvorel)))

pshm <- prune_taxa(names(sort(taxa_sums(psvorel), T))[1:TOPN], psvorel)



# R version 4.5.0 (2025-04-11) -- "How About a Twenty-Six"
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

set.seed(1333)
setwd("/home/jlamm1/Projects/Pretrain_validation_data_prep/")
suffix = "ravel_mar" 
setwd(paste0(getwd(),"/",suffix ))
path = "/media/scratch/john/pretraining_testing_sets/ravel_mar"
map_filename ="ravel_mar_meta"
speciate_db = "vSpeciateIT_V3V4"
#------------------------------
# Filtering and Trimming
#------------------------------
raw = file.path(path)

fnFs <- sort(list.files(raw, pattern="_1.fastq", full.names=TRUE)) # Just the forward read files
fnRs <- sort(list.files(raw, pattern="_2.fastq", full.names=TRUE)) # Just the reverse read files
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
fout <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(250,250), trimLeft=c(30,30),
                      verbose=TRUE, maxEE=c(2,2), multithread=TRUE)
fout # Check on the filtering
f_df <- fout %>%
  as.data.frame() %>%
  mutate(read_diff = reads.out-reads.in, ratio = reads.out/reads.in)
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
seqtab.filt <- seqtab[, nchar(colnames(seqtab)) %in% c(seq(382, 422))]
table(nchar(getSequences(seqtab.filt)))

# Now let's get rid of chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab.filt, method="consensus", multithread=TRUE, verbose=TRUE)
# Identified 2100 bimeras out of 8137 input sequences.

write.csv(seqtab.nochim, file = "seqtab.nochim_ravel_mar.csv")
saveRDS(seqtab.nochim, "seqtab.nochim_ravel_mar.rds")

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
write.csv(track, file="track_ravel_mar.csv")

# Classify taxonomy using speciateIT
# Create the input file needed by speciateIT

sink(paste0("asvs_",suffix,".fasta"))
for (seqf in colnames(seqtab.nochim))
{
  cat(">",seqf,"\n",seqf,"\n", sep="")
}
sink()

system(paste0("speciateIT/bin/linux//classify -d speciateIT/vSpeciateDB_models/",speciate_db,"/" , speciate_db, " -i ",  "asvs_", suffix,".fasta -o SITout_", suffix ))
system(paste0("cp SITout_", suffix,"/MC_order7_results.txt taxclass_", suffix, ".csv"))

#system(paste0("vi taxclass_",suffix,  ".csv"))
#system("ASV     GSN     PP      nDecisions")
#system("ASV     GSN     PP      nDecisions

### Prepping Taxa MC to be Tax table for phyloseq
taxaMC = as.matrix(read.csv(paste0("taxclass_",suffix, ".csv"), sep="\t"))
## Moving ASV to rownames
rownames(taxaMC) <-  taxaMC[,1]
taxaMC<- taxaMC[, c(2, 1),drop = FALSE]
### Keeping only GSN column 


# Classify taxonomy using the Silva database
#taxasilva <- assignTaxonomy(seqtab.nochim, "Genomes/silva_nr99_v138.1_train_set.fa.gz", multithread=TRUE)
#taxaplussilva <- addSpecies(taxasilva, "Genomes/silva_species_assignment_v138.1.fa.gz", verbose=TRUE)
# 406 out of 6037 were assigned to the species level.
# Of which 361 had genera consistent with the input table.

#write.csv(taxasilva, file="taxasilva.csv")
#write.csv(taxaplussilva, file="taxaplussilva.csv")

### Prepping Mapping File
map_csv <-read.csv(paste0(path,"/", map_filename, ".csv"))  %>% 
  mutate(Sample.Name =paste0( str_sub(Sample.ID,1,4 ), Time.in.study)) 

### have to match metadata I pulled from their paper with SRR ID 
sra_csv <- read.csv(paste0(path,"/", "ravel_mar_SRA", ".csv")) %>% 
  left_join(map_csv, by = "Sample.Name")

write.table(sra_csv, paste0(paste0(path, map_filename, ".txt")), sep = "\t", row.names = FALSE, quote = FALSE)


## Import the mapping file
map <- import_qiime_sample_data( paste0(path, map_filename, ".txt"))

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
pssilva <- phyloseq(otu_table(seqtab.nochim_ravel_mar, taxa_are_rows=FALSE),  sample_data(map), tax_table(taxaMC))
pssilva
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 6037 taxa and 443 samples ]
# sample_data() Sample Data:       [ 443 samples by 10 sample variables ]
# tax_table()   Taxonomy Table:    [ 6037 taxa by 7 taxonomic ranks ]





# Prevalence Filter (Remove OTUs that appear in only 1 sample)
pssilvaprev = filter_taxa(pssilva, function(x) sum(x > 0) > 1, TRUE)
pssilvaprev
# phyloseq-class experiment-level object
# phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 506 taxa and 82 samples ]
#sample_data() Sample Data:       [ 82 samples by 58 sample variables ]
#tax_table()   Taxonomy Table:    [ 506 taxa by 1 taxonomic ranks ]
# This filter removed all otus that only appeared in 1 sample

# Abundance Filter (Remove OTUs at less than 0.01 percent of reads)
fractionthreshold = 0.0001
remainingreads = sum(taxa_sums(pssilvaprev))
readsthreshold = fractionthreshold * remainingreads
pssilvafiltered = filter_taxa(pssilvaprev, function(x) sum(x) > readsthreshold, TRUE)
pssilvafiltered
#otu_table()   OTU Table:         [ 204 taxa and 82 samples ]
#sample_data() Sample Data:       [ 82 samples by 58 sample variables ]
#tax_table()   Taxonomy Table:    [ 204 taxa by 4 taxonomic ranks ]
# This filter removed all remaining otus that were less than 0.01% of reads
View(tax_table(pssilvafiltered))
## Curate some species and Add GS column to the tax_table
# This can be used to get a file of sequence variants to blast offline

# Tax Glom to GSN level to merge all ASVs that are assigned the same GSN
pssilvafilteredglomspecies = tax_glom(pssilvafiltered, taxrank="GSN", NArm=FALSE)

psilva_gsn_glom_rel <- transform_sample_counts(pssilvafilteredglomspecies, function(OTU) OTU/sum(OTU))

library(tidyverse)

pssilvafilteredglomspecies_df <- psilva_gsn_glom_rel %>% psmelt() %>% select(-OTU) %>% 
  pivot_wider(names_from = "GSN", values_from = "Abundance") 


write.csv(pssilvafilteredglomspecies_df, file = paste0("./", suffix, "_speciateIT_abundance.csv") )
pssilvafilteredglomspecies_df <- read.csv(file = paste0("./", suffix, "_speciateIT_abundance.csv"))

### Add BV Status 

nugent_dat <- pssilvafilteredglomspecies_df %>%
  mutate(Subject.ID = str_sub(Sample.Name, 1,3 )) %>% 
  arrange(Subject.ID, Time.in.study) %>% 
  group_by(Subject.ID)  %>% 
  filter(!is.na(Sample.ID)) %>% 
  mutate( Nugent.Score = case_when( is.na(Nugent.Score) ~ 0, T ~ Nugent.Score), 
          BV = Nugent.Score >= 7,
          #start_of_pair = BV & lead(BV, default = F),
          BV_diag_day = Time.in.study[first(which(BV))],
          sample_type = case_when(any(Nugent.Score >= 7) ~ "case",  T ~ "control"),
          type_strict = case_when(any(is.na(BV_diag_day)) ~ "non_BV",  T ~ "case")) %>% 
  filter(Time.in.study <  BV_diag_day| is.na(BV_diag_day),
         (BV_diag_day-Time.in.study ) <=  14 | is.na(BV_diag_day) ) %>% 
  select(Sample.ID, Time.in.study, Subject.ID,  Nugent.Score,BV,BV_diag_day,sample_type, everything())  %>% 
  mutate(BV_status = case_when(sample_type == "case" ~ "preiBV", sample_type == "control" ~ "Healthy" )) %>% 
  select(BV_status,Subject.ID, everything()) %>% 
  ungroup()
nugent_dat %>% select(Subject.ID) %>% unique() %>% dim(.)
#nugent_dat <- nugent_dat[-sample(which(nugent_dat$BV_status == "Healthy"), 200),] 

case_num <- nugent_dat %>% filter(sample_type == "case") %>% select(Subject.ID) %>% dim(.) #%>%  unique() %>% dim(.)
con_num <- nugent_dat %>% filter(sample_type == "control") %>% select(Subject.ID) %>% dim(.)  #%>%  unique() %>% dim(.)

save_test <- nugent_dat[,-c(3:51)] %>% 
  rename( "Bvtype" = "BV_status", "Sample" = "Subject.ID") %>% 
  select(Bvtype, Sample, everything()) %>% select(-Sample, -type_strict)

write.csv(save_test, file = "Data/Validation_sets/ravel_mar_validation_set.csv")

#### Creating Subsets of the data 

taxa_n <- c( 20, 12,9,7,5,3)
R_BV_subsets <- list()

for(n in taxa_n){
  
  R_BV_subsets[[paste(n)]] <- read.csv(file = paste0("Data/Subsets/R_BV_top_",n,".csv"))
  
}

### Recreating Data subsets for mar data and saving
## setting all bact not found in the top 40 R/K datasets to 0
mar_data_subset <- list()
for(n in taxa_n){
  
  mar_data_subset[[paste(n)]] <- save_test %>% mutate(Sample = 0) %>% select(Sample, everything()) %>% 
    mutate(g_Barnesiella = 0, Varibaculum_timonense_A = 0, Finegoldia_magna = 0, `Streptococcus_pseudopneumoniae` = 0,
           `Prevotella_disiens` = 0, `Staphylococcus_aureus` = 0, `Prevotella_sp000758925` = 0, `Dialister_micraerophilus` = 0, `o_Saccharofermentanales` = 0,
           `Corynebacterium_aurimucosum` = 0, `Faecalibacterium_prausnitzii` = 0,
           `Limosilactobacillus_caviae` = 0, `Barnesiella_intestinihominis`=0, `f_Oscillospiraceae`=0, `Limosilactobacillus_coleohominis`=0,  `Haemophilus_influenzae`=0,
           
           g_Megamonas = 0, 
           `Ventricola_sp004557905` = 0, `Corynebacterium_sp001767255` = 0, `Prevotella_copri` = 0, `Fenollaria_massiliensis` = 0,
           `g_Bacteroides` = 0, `Corynebacterium_mucifaciens` = 0, `Pseudoglutamicibacter_albus` = 0, `g_Peptostreptococcus` = 0, `f_Lachnospiraceae` = 0, `f_Pasteurellaceae`=0,  `Prevotella_corporis` = 0) %>%  
    select(colnames(R_BV_subsets[[paste(n)]])[2:ncol(R_BV_subsets[[paste(n)]])]) %>% na.omit()
  
  write.csv(mar_data_subset[[paste(n)]], file = paste0("Data/Validation_sets/ravel_mar_validation_set_top_",n ,".csv")) 
}

##########################################################################


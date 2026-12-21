# Install packages needed 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.22")
BiocManager::install("limma")
BiocManager::install("pcaExplorer")
BiocManager::install("Glimma")
BiocManager::install("DESeq2")

library( "DESeq2" )
library(dplyr)
library(ashr)
####Part 1: Generating a normalized read count file from raw read counts with gene names, and creating results from DESeq2 package

#Prep and merge raw count and metadata files from both sequencing replicates/batches
install.packages("openxlsx")

library("readxl") 
library("dplyr") 
library("tibble")
library("openxlsx")

#Load raw read count files
veo_data <- read.csv("veodiff.counts.csv", header = T, row.names = "gene_id")
ceo_data <- read.csv("ceoveo.counts.csv", header = T, row.names = "gene_id")

data_merge <- merge(veo_data, ceo_data, by = "row.names") 
Coldata<-read.csv("coldata.csv", header=T,)

#Transform Subread feature count file so that its suitable for DESeq2 & create metadata file
countdata <- as.data.frame(data_merge)
metadata <- as.data.frame(Coldata)
rownames(countdata) <- countdata[, 1]
countdata <- countdata[, -1]
rownames(metadata) <- metadata[, 1]
metadata <- metadata[, -1]
#make sure that the column names of count data are the same as IDS from metadata (ColData) file
head(countdata)
head(metadata)
names(countdata)
metadata$ID
all(names(countdata)==metadata$ID)

#remove NAs
countdata[is.na(countdata)] <- 0

#create DESeq data matrix, link count data to meta data
ddsM <- DESeqDataSetFromMatrix(countData = countdata,
                               colData = metadata,
                               design = ~ type.state + donor)

#run DESeq2 on all samples: the program includes library size normalization, inf=disable outlier replacement
ddsDEM <- DESeq(ddsM, minReplicatesForReplace=Inf)  

#export normalized read count
normCounts <- counts(ddsDEM, normalized = T)
View(normCounts)

write.csv(normCounts, "norm.counts.csv")

#Now let's pull out only significant DEGs that have a corrected p-value of < 0.05 (default is 0.1)
#for proliferating CEOs vs proliferating VEOs
veovsceo <- results(ddsDEM, contrast=c("type.state", "veo.pro","ceo.pro"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(veovsceo)
write.csv(as.data.frame(veovsceo), 
          file="veovsceo.csv")

#for proliferating VEOs vs differentiated VEOs
provsdif <- results(ddsDEM, contrast=c("type.state", "veo.dif","veo.pro"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(provsdif)
write.csv(as.data.frame(provsdif), 
          file="provsdif.csv")

#for undifferentiated VEOs vs differentiated VEOs
undifvsdif <- results(ddsDEM, contrast=c("type.state", "veo.dif","veo.undif"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(undifvsdif)
write.csv(as.data.frame(undifvsdif), 
          file="undifvsdif.csv")

#for SVF differentiated VEOs vs ALI differentiated VEOs
alivssvf <- results(ddsDEM, contrast=c("type.state", "veo.dif","veo.dif.ali"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(alivssvf)
write.csv(as.data.frame(alivssvf), 
          file="alivssvf.csv")

####Part 2: Plotting and Heatmaps ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
library(pheatmap)
library(ggplot2)
BiocManager::install('PCAtools')
library(PCAtools)
library("RColorBrewer")
BiocManager::install("ReportingTools")
BiocManager::install("regionReport")
BiocManager::install("pcaExplorer")
BiocManager::install("iSEE")
BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)
BiocManager::install('biocLite')
install.packages("devtools"); library(devtools)
install.packages("VennDiagram")
library(VennDiagram)
library(limma)

#PCA plot 
#Step one is transforming the normalized count 
#for small data sets (n <30), rlog is a better method of data transformation 
#rlog outperforms VST when there is a wide range of sequencing depth across samples (an order of magnitude)
# Going to re-do transformation with rlog
veo_ld <- rlog(ddsDEM, blind = FALSE)
head(assay(veo_ld), 3)
#PCA plot after data transformation 
pca <- plotPCA(veo_ld, intgroup=c("type.state"), returnData = TRUE)
view(pca)
percentVar <- round(100 * attr(pca, "percentVar"))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GSEA ANALYSIS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("Biobase")
install.packages(c("GSA","bitops","Cairo"), repos = "https://cran.rstudio.com")

BiocManager::install("topGO")
BiocManager::install("KEGGREST", force = TRUE)
BiocManager::install("fgsea")
install.packages("data.table")
BiocManager::install("ReactomePA")
BiocManager::install("tibble", force = TRUE)
BiocManager::install("org.Hs.eg.db", force = TRUE)
install.packages("tidyverse")
install.packages("enrichplot")


library(fgsea)
library(data.table)
library(ggplot2)
library(ReactomePA)
library(tidyr)
library(DESeq2)
library(dplyr)
library(reshape2)
library(org.Hs.eg.db)
library(tibble)
library(AnnotationDbi)
library(biomartr)
library(tidyverse)
library(enrichplot)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")

# Map Ensembl gene IDs to the symbol. First, create a mapping table.
veovsceo <- read.csv("veovsceo.csv")
veovsceo_map <- select(
  org.Hs.eg.db,
  keys = veovsceo$X,
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)
veovsceo_named <- merge(veovsceo, veovsceo_map, by.x = "X", by.y = "ENSEMBL", all.x = TRUE)
veovsceo_tib <- as_tibble(veovsceo_named)
write.csv(as.data.frame(veovsceo_named), 
          file="veovsceo_named.csv")

provsdif <- read.csv("provsdif.csv")
provsdif_map <- select(
  org.Hs.eg.db,
  keys = provsdif$X,
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)
provsdif_named <- merge(provsdif, provsdif_map, by.x = "X", by.y = "ENSEMBL", all.x = TRUE)
provsdif_tib <- as_tibble(provsdif_named)
write.csv(as.data.frame(provsdif_named), 
          file="provsdif_named.csv")

undifvsdif <- read.csv("undifvsdif.csv")
undifvsdif_map <- select(
  org.Hs.eg.db,
  keys = undifvsdif$X,
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)
undifvsdif_named <- merge(undifvsdif, undifvsdif_map, by.x = "X", by.y = "ENSEMBL", all.x = TRUE)
undifvsdif_tib <- as_tibble(undifvsdif_named)
write.csv(as.data.frame(undifvsdif_named), 
          file="undifvsdif_named.csv")

alivssvf <- read.csv("alivssvf.csv")
alivssvf_map <- select(
  org.Hs.eg.db,
  keys = alivssvf$X,
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)
alivssvf_named <- merge(alivssvf, alivssvf_map, by.x = "X", by.y = "ENSEMBL", all.x = TRUE)
alivssvf_tib <- as_tibble(alivssvf_named)
write.csv(as.data.frame(alivssvf_named), 
          file="alivssvf_named.csv")

veovsceo_tib <- read.csv("veovsceo_named.csv")
veovsceo_tib <- as_tibble(veovsceo_tib)

provsdif_tib <- read.csv("provsdif_named.csv")
provsdif_tib <- as_tibble(provsdif_tib)

undifvsdif_tib <- read.csv("undifvsdif_named.csv")
undifvsdif_tib <- as_tibble(undifvsdif_tib)

alivssvf_tib <- read.csv("alivssvf_named.csv")
alivssvf_tib <- as_tibble(alivssvf_tib)

# remove the NAs, averaging statistics for a multi-hit symbol
veovsceo_tib <- veovsceo_tib %>% 
  dplyr::select(gene_id, log2FoldChange) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(gene_id) %>% 
  summarize(log2FoldChange=mean(log2FoldChange))

# creating  a named vector [ranked genes]
veovsceo_genes_ranks <- deframe(veovsceo_tib)
head(veovsceo_genes_ranks, 20)

#fgsea analysis and results
veovsceo_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=veovsceo_genes_ranks, minSize=5, maxSize=500, nPermSimple = 10000)

#tidy the results
veovsceo_reactome_tidy <- veovsceo_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

#show in table 
veovsceo_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

# remove the NAs, averaging statistics for a multi-hit symbol
provsdif_tib <- provsdif_tib %>% 
  dplyr::select(gene_id, log2FoldChange) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(gene_id) %>% 
  summarize(log2FoldChange=mean(log2FoldChange))

# creating  a named vector [ranked genes]
provsdif_genes_ranks <- deframe(provsdif_tib)
head(provsdif_genes_ranks, 20)

#fgsea analysis and results
provsdif_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=provsdif_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)

#tidy the results
provsdif_reactome_tidy <- provsdif_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

#show in table 
provsdif_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

# remove the NAs, averaging statistics for a multi-hit symbol
undifvsdif_tib <- undifvsdif_tib %>% 
  dplyr::select(gene_id, log2FoldChange) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(gene_id) %>% 
  summarize(log2FoldChange=mean(log2FoldChange))

# creating  a named vector [ranked genes]
undifvsdif_genes_ranks <- deframe(undifvsdif_tib)
head(undifvsdif_genes_ranks, 20)

#fgsea analysis and results
undifvsdif_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=undifvsdif_genes_ranks, minSize=5, maxSize=500, nPermSimple = 10000)

#tidy the results
undifvsdif_reactome_tidy <- undifvsdif_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

#show in table 
undifvsdif_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

# remove the NAs, averaging statistics for a multi-hit symbol
alivssvf_tib <- alivssvf_tib %>% 
  dplyr::select(gene_id, log2FoldChange) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(gene_id) %>% 
  summarize(log2FoldChange=mean(log2FoldChange))

# creating  a named vector [ranked genes]
alivssvf_genes_ranks <- deframe(alivssvf_tib)
head(alivssvf_genes_ranks, 20)

#fgsea analysis and results
alivssvf_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=alivssvf_genes_ranks, minSize=5, maxSize=500, nPermSimple = 10000)

#tidy the results
alivssvf_reactome_tidy <- alivssvf_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

#show in table 
alivssvf_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

veovsceo_reactome_tidy <- veovsceo_reactome_tidy %>%
  mutate(across(where(is.list), ~ map_chr(.x, paste, collapse = "; ")))
provsdif_reactome_tidy <- provsdif_reactome_tidy %>%
  mutate(across(where(is.list), ~ map_chr(.x, paste, collapse = "; ")))
undifvsdif_reactome_tidy <- undifvsdif_reactome_tidy %>%
  mutate(across(where(is.list), ~ map_chr(.x, paste, collapse = "; ")))
alivssvf_reactome_tidy <- alivssvf_reactome_tidy %>%
  mutate(across(where(is.list), ~ map_chr(.x, paste, collapse = "; ")))
write.csv(as.data.frame(veovsceo_reactome_tidy), 
          file="veovsceo_reactome_tidy.csv")
write.csv(as.data.frame(provsdif_reactome_tidy), 
          file="provsdif_reactome_tidy.csv")
write.csv(as.data.frame(undifvsdif_reactome_tidy), 
          file="undifvsdif_reactome_tidy.csv")
write.csv(as.data.frame(alivssvf_reactome_tidy), 
          file="alivssvf_reactome_tidy.csv")
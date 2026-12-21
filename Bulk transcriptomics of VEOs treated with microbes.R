# Install packages needed 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.18")
BiocManager::install("limma")
BiocManager::install("pcaExplorer")
BiocManager::install("Glimma")
BiocManager::install("DESeq2")

library( "DESeq2" )
library(dplyr)
library(ashr)

browseVignettes("DESeq2")

####Part 1: Generating a normalized read count file from raw read counts with gene names, and creating results from DESeq2 package

#Prep and merge raw count and metadata files from both sequencing replicates/batches
install.packages("openxlsx")

library("readxl") 
library("dplyr") 
library("tibble")
library("openxlsx")

counts_1 <- read_excel("gene_count2.xlsx")


write.csv(counts_1,"gene_count.csv")

#Load raw read count file from MiGS/SeqCenter
veo_data <- read.csv("gene_count.csv", header = T)
veo_data_sum <- veo_data %>% 
  group_by(gene_name) %>% 
  summarise(across(.cols = starts_with("V"),.fns = sum))
write.csv(veo_data_sum, "veo_data_sum.csv")
sum_data <- read.csv("veo_data_sum.csv", header = T, row.names = "gene_name")

View(sum_data)

Coldata<-read.csv("coldata2.csv", header=T,)


#Transform Subread feature count file so that its suitable for DESeq2 & create metadata file
countdata <- as.data.frame(sum_data)
metadata <- as.data.frame(Coldata)
countdata <- countdata[,-1]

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
                               design = ~ Treat.type)

#run DESeq2 on all samples: the program includes library size normalization, inf=disable outlier replacement
ddsDEM <- DESeq(ddsM, minReplicatesForReplace=Inf)  

#export normalized read count
normCounts <- counts(ddsDEM, normalized = T)
View(normCounts)

write.csv(normCounts, "Normalized.counts.csv")

#Now let's pull out only significant DEGs that have a corrected p-value of < 0.05 (default is 0.1)
#for SVF vs L. crispatus - 802
svfvscrisp_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.c","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvscrisp_802)

write.csv(as.data.frame(svfvscrisp_802), 
          file="svfvscrisp_802.csv")

#for SVF vs L. crispatus - 803
svfvscrisp_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.c","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvscrisp_803)

write.csv(as.data.frame(svfvscrisp_803), 
          file="svfvscrisp_803.csv")

#for SVF vs L. crispatus - 806
svfvscrisp_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.c","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvscrisp_806)

write.csv(as.data.frame(svfvscrisp_806), 
          file="svfvscrisp_806.csv")

#for SVF vs L. crispatus - 807
svfvscrisp_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.c","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvscrisp_807)

write.csv(as.data.frame(svfvscrisp_807), 
          file="svfvscrisp_807.csv")

#for SVF vs L. iners - 802
svfvsiners_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.i","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsiners_802)

write.csv(as.data.frame(svfvsiners_802), 
          file="svfvsiners_802.csv")

#for SVF vs L. iners - 803
svfvsiners_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.i","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsiners_803)

write.csv(as.data.frame(svfvsiners_803), 
          file="svfvsiners_803.csv")

#for SVF vs L. iners - 806
svfvsiners_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.i","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsiners_806)

write.csv(as.data.frame(svfvsiners_806), 
          file="svfvsiners_806.csv")

#for SVF vs L. iners - 807
svfvsiners_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.i","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsiners_807)

write.csv(as.data.frame(svfvsiners_807), 
          file="svfvsiners_807.csv")

#for SVF vs G. vaginalis - 802
svfvsgard_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.v","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgard_802)

write.csv(as.data.frame(svfvsgard_802), 
          file="svfvsgard_802.csv")

#for SVF vs G. vaginalis - 803
svfvsgard_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.v","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgard_803)

write.csv(as.data.frame(svfvsgard_803), 
          file="svfvsgard_803.csv")

#for SVF vs G. vaginalis - 806
svfvsgard_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.v","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgard_806)

write.csv(as.data.frame(svfvsgard_806), 
          file="svfvsgard_806.csv")

#for SVF vs G. vaginalis - 807
svfvsgard_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.v","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgard_807)

write.csv(as.data.frame(svfvsgard_807), 
          file="svfvsgard_807.csv")

#for SVF vs UPEC - 802
svfvsupec_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.U","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsupec_802)

write.csv(as.data.frame(svfvsupec_802), 
          file="svfvsupec_802.csv")

#for SVF vs UPEC - 803
svfvsupec_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.U","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsupec_803)

write.csv(as.data.frame(svfvsupec_803), 
          file="svfvsupec_803.csv")

#for SVF vs UPEC - 806
svfvsupec_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.U","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsupec_806)

write.csv(as.data.frame(svfvsupec_806), 
          file="svfvsupec_806.csv")

#for SVF vs UPEC - 807
svfvsupec_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.U","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsupec_807)

write.csv(as.data.frame(svfvsupec_807), 
          file="svfvsupec_807.csv")

#for SVF vs L. gasseri - 802
svfvsgass_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.g","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgass_802)

write.csv(as.data.frame(svfvsgass_802), 
          file="svfvsgass_802.csv")

#for SVF vs L. gasseri - 803
svfvsgass_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.g","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgass_803)

write.csv(as.data.frame(svfvsgass_803), 
          file="svfvsgass_803.csv")

#for SVF vs L. gasseri - 806
svfvsgass_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.g","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgass_806)

write.csv(as.data.frame(svfvsgass_806), 
          file="svfvsgass_806.csv")

#for SVF vs L. gasseri - 807
svfvsgass_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.g","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgass_807)

write.csv(as.data.frame(svfvsgass_807), 
          file="svfvsgass_807.csv")

#for SVF vs GBS - 802
svfvsgbs_802 <- results(ddsDEM, contrast=c("Line.Treat", "802.G","802.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgbs_802)

write.csv(as.data.frame(svfvsgbs_802), 
          file="svfvsgbs_802.csv")

#for SVF vs GBS - 803
svfvsgbs_803 <- results(ddsDEM, contrast=c("Line.Treat", "803.G","803.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgbs_803)

write.csv(as.data.frame(svfvsgbs_803), 
          file="svfvsgbs_803.csv")

#for SVF vs GBS - 806
svfvsgbs_806 <- results(ddsDEM, contrast=c("Line.Treat", "806.G","806.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgbs_806)

write.csv(as.data.frame(svfvsgbs_806), 
          file="svfvsgbs_806.csv")

#for SVF vs GBS - 807
svfvsgbs_807 <- results(ddsDEM, contrast=c("Line.Treat", "807.G","807.S"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
summary(svfvsgbs_807)

write.csv(as.data.frame(svfvsgbs_807), 
          file="svfvsgbs_807.csv")

############################################## Grouped by line type ########################
#for SVF vs L. crispatus vaginal lines
svfvscrisp_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.cri","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvscrisp_vag), 
          file="svfvscrisp_vag.csv")
#for SVF vs L. crispatus endometrial lines
svfvscrisp_end <- results(ddsDEM, contrast=c("Treat.type", "end.cri","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvscrisp_end), 
          file="svfvscrisp_end.csv")
#for SVF vs L. gasseri vaginal lines
svfvsgas_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.gas","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgas_vag), 
          file="svfvsgas_vag.csv")
#for SVF vs L.gasseri endometrial lines
svfvsgas_end <- results(ddsDEM, contrast=c("Treat.type", "end.gas","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgas_end), 
          file="svfvsgas_end.csv")
#for SVF vs L. iners vaginal lines
svfvsiners_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.ine","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsiners_vag), 
          file="svfvsiners_vag.csv")
#for SVF vs L.iners endometrial lines
svfvsiners_end <- results(ddsDEM, contrast=c("Treat.type", "end.ine","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsiners_end), 
          file="svfvsiners_end.csv")
#for SVF vs G. vaginalis vaginal lines
svfvsgard_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.gar","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgard_vag), 
          file="svfvsgard_vag.csv")
#for SVF vs G. vaginalis endometrial lines
svfvsgard_end <- results(ddsDEM, contrast=c("Treat.type", "end.gar","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgard_end), 
          file="svfvsgard_end.csv")
#for SVF vs UPEC vaginal lines
svfvsupec_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.UPE","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsupec_vag), 
          file="svfvsupec_vag.csv")
#for SVF vs UPEC endometrial lines
svfvsupec_end <- results(ddsDEM, contrast=c("Treat.type", "end.UPE","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsupec_end), 
          file="svfvsupec_end.csv")
#for SVF vs GBS vaginal lines
svfvsgbs_vag <- results(ddsDEM, contrast=c("Treat.type", "vag.GBS","vag.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgbs_vag), 
          file="svfvsgbs_vag.csv")
#for SVF vs UPEC endometrial lines
svfvsgbs_end <- results(ddsDEM, contrast=c("Treat.type", "end.GBS","end.SVF"), alpha = 0.05, cooksCutoff=FALSE, lfcThreshold = 1) 
write.csv(as.data.frame(svfvsgbs_end), 
          file="svfvsgbs_end.csv")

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

#before PCA plot, heat map of sample distances to assess overall similarity between samples 
veo_sampleDists <- dist(t(assay(veo_ld)))
veo_sampleDists

#GDM_murine_sampleDistsHL <- dist(t(assay(GDMmurinerldHL)))

veo_sampleDistMatrix <- as.matrix( veo_sampleDists )
rownames(veo_sampleDistMatrix) <- paste(veo_ld$ID)
colnames(veo_sampleDistMatrix) <- colData(ddsDEM)$ID
#colors2 <- colorRampPalette( rev(brewer.pal(3, "Set3")) )(255)
#up to here 9.23 -> update color data frame, order of GDM and control samples 
#code to put color coding box above heat map, additional factors like burden, diabetic status, etc.
my_sample_col <- data.frame("Treatment" = c(rep("Crispatus",1),rep("Gasseri",1), rep("Iners",1),rep("G. vaginalis",1), rep("UPEC",1),rep("GBS",1),rep("SVF",1),rep("M35",1),rep("M51",1),
                                            rep("Crispatus",1),rep("Gasseri",1), rep("Iners",1),rep("G. vaginalis",1), rep("UPEC",1),rep("GBS",1),rep("SVF",1),rep("M35",1),
                                            rep("Crispatus",1),rep("Gasseri",1), rep("Iners",1),rep("G. vaginalis",1), rep("UPEC",1),rep("GBS",1),rep("SVF",1),rep("M35",1),rep("M51",1),
                                            rep("Crispatus",1),rep("Gasseri",1), rep("Iners",1),rep("G. vaginalis",1), rep("UPEC",1),rep("GBS",1),rep("SVF",1),rep("M35",1),rep("M51",1)))

my_sample_col2 <- data.frame (("Line" = c(rep("VEO802",9),rep("VEO803",8), 
rep("VEO806",9), rep("VEO807",9))))
rownames(my_sample_col) <- colnames(GDM_murine_sampleDistMatrix)
pheatmap(veo_sampleDistMatrix,annotation_col = my_sample_col ,annotation_names_col2 = my_sample_col2,
         clustering_distance_rows = veo_sampleDists ,
         clustering_distance_cols = veo_sampleDists, colors = blues9) 

anno_colors_3 = list(Line = c(VEO802 = "gray60", VEO803 = "slategray3", VEO806 = "palegreen4", VEO807 = "plum4"))

heatmap2 <- pheatmap(veo_sampleDistMatrix, annotation_col = my_sample_col2, annotation_colors = anno_colors_3)

#PCA plot after data transformation 
plotPCA(veo_ld, intgroup=c("Treatment", "Line"))

#Can also customize PCA plot using ggplot function
pcaData2 <- plotPCA(veo_ld, intgroup=c("Treatment", "Line"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData2, "percentVar"))
PCA_plot_final <- ggplot(pcaData2, aes(PC1, PC2, color=Treatment, shape=Line)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  coord_fixed() +
  #geom_text_repel(label=paste(metadata$ID), size = 3, max.overlaps = Inf) + 
  xlim(-50,100) + ylim(-25,50) +
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),legend.title = element_text(size=14), legend.text = element_text(size=14),
        panel.background = element_blank(), axis.text.x = element_text(size = 14), legend.spacing.y = unit(0.1, 'cm'), legend.position = 'right', 
        axis.text.y = element_text(size = 14), axis.title=element_text(size = 14)) 

PCA_plot_final
#publication quality png export
ggsave(PCA_plot_final, file="PCA_treatments.png", dpi = 300)



#Volcano plots
#SVF vs Crispatus
res_svfvscrisp_sig <-read.csv("res_svfvscrisp_sig.csv", header = T)

volc_svfvscrisp <- EnhancedVolcano(res_svfvscrisp_sig,
                                  lab = res_svfvscrisp_sig[,1],
                                  x = 'log2FoldChange',
                                  y = 'padj',
                                  xlab = bquote(~Log[2]~ "fold change"),
                                  title = 'SVF vs L. crispatus',
                                  #subtitle = 'GDM vs. control',
                                  pCutoff = 1e-1,
                                  FCcutoff = 1.5,
                                  pointSize = 10,
                                  selectLab = c('EIF5B','MAVS','SERPINE2','IGFN1'),
                                  labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                  col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                  colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                  gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvscrisp, file="volc_svfvscrisp.png", dpi = 300, width = 9, height = 9)

#SVF vs Gasseri
res_svfvsgass_sig <-read.csv("res_svfvsgass_sig.csv", header = T)

volc_svfvsgass <- EnhancedVolcano(res_svfvsgass_sig,
                                   lab = res_svfvsgass_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'SVF vs L. gasseri',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 1e-1,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsgass, file="volc_svfvsgass.png", dpi = 300, width = 9, height = 9)

#SVF vs iners
res_svfvsiners_sig <-read.csv("res_svfvsiners_sig.csv", header = T)

volc_svfvsiners <- EnhancedVolcano(res_svfvsiners_sig,
                                  lab = res_svfvsgass_sig[,1],
                                  x = 'log2FoldChange',
                                  y = 'padj',
                                  xlab = bquote(~Log[2]~ "fold change"),
                                  title = 'SVF vs L. iners',
                                  #subtitle = 'GDM vs. control',
                                  pCutoff = 1e-1,
                                  FCcutoff = 1.5,
                                  pointSize = 10,
                                  #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                  labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                  col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                  colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                  gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

volc_svfvsiners
ggsave(volc_svfvsiners, file="volc_svfvsiners.png", dpi = 300, width = 9, height = 9)

#SVF vs gardnerella
res_svfvsgv_sig <-read.csv("res_svfvsgv_sig.csv", header = T)

volc_svfvsgv <- EnhancedVolcano(res_svfvsgv_sig,
                                   lab = res_svfvsgv_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'SVF vs G. vaginalis',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 1e-1,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsgv, file="volc_svfvsgv.png", dpi = 300, width = 9, height = 9)

#SVF vs UPEC
res_svfvsupec_sig <-read.csv("res_svfvsupec_sig.csv", header = T)

volc_svfvsupec <- EnhancedVolcano(res_svfvsupec_sig,
                                lab = res_svfvsupec_sig[,1],
                                x = 'log2FoldChange',
                                y = 'padj',
                                xlab = bquote(~Log[2]~ "fold change"),
                                title = 'SVF vs UPEC',
                                #subtitle = 'GDM vs. control',
                                pCutoff = 1e-1,
                                FCcutoff = 1.5,
                                pointSize = 10,
                                selectLab = c('BTNL2','C4BPB','IGFN1','PCDHA1'),
                                labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsupec, file="volc_svfvsupec.png", dpi = 300, width = 9, height = 9)

#Crisp vs UPEC
res_crispvsupec_sig <-read.csv("res_crispvsupec_sig.csv", header = T)

volc_crispvsupec <- EnhancedVolcano(res_crispvsupec_sig,
                                  lab = res_crispvsupec_sig[,1],
                                  x = 'log2FoldChange',
                                  y = 'padj',
                                  xlab = bquote(~Log[2]~ "fold change"),
                                  title = 'L. crispatus vs UPEC',
                                  #subtitle = 'GDM vs. control',
                                  pCutoff = 1e-1,
                                  FCcutoff = 1.5,
                                  pointSize = 10,
                                  #selectLab = c('CST4','C4BPB','IGFN1','PCDHA1'),
                                  labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                  col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                  colAlpha = 0.85,xlim = c(-25, 25), ylim = c(0, 2.5), drawConnectors = TRUE,
                                  gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_crispvsupec, file="volc_crispvsupec.png", dpi = 300, width = 9, height = 9)

#SVF vs GBS
res_svfvsgbs_sig <-read.csv("res_svfvsgbs_sig.csv", header = T)

volc_svfvsgbs <- EnhancedVolcano(res_svfvsupec_sig,
                                  lab = NA,
                                  x = 'log2FoldChange',
                                  y = 'padj',
                                  xlab = bquote(~Log[2]~ "fold change"),
                                  title = 'SVF vs GBS',
                                  #subtitle = 'GDM vs. control',
                                  pCutoff = 1e-1,
                                  FCcutoff = 1.5,
                                  pointSize = 10,
                                  #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                  labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                  col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                  colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                  gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsgbs, file="volc_svfvsgbs.png", dpi = 300, width = 9, height = 9)

#SVF vs M35
res_svfvsm35_sig <-read.csv("res_svfvsm35_sig.csv", header = T)

volc_svfvsm35 <- EnhancedVolcano(res_svfvsm35_sig,
                                 lab = res_svfvsm35_sig[,1],
                                 x = 'log2FoldChange',
                                 y = 'padj',
                                 xlab = bquote(~Log[2]~ "fold change"),
                                 title = 'SVF vs MVS035',
                                 #subtitle = 'GDM vs. control',
                                 pCutoff = 1e-1,
                                 FCcutoff = 1.5,
                                 pointSize = 10,
                                 #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                 labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                 col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                 colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                 gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsm35, file="volc_svfvsm35.png", dpi = 300, width = 9, height = 9)

#SVF vs M51
res_svfvsm51_sig <-read.csv("res_svfvsm51_sig.csv", header = T)

volc_svfvsm51 <- EnhancedVolcano(res_svfvsm51_sig,
                                 lab = res_svfvsm51_sig[,1],
                                 x = 'log2FoldChange',
                                 y = 'padj',
                                 xlab = bquote(~Log[2]~ "fold change"),
                                 title = 'SVF vs MVS051',
                                 #subtitle = 'GDM vs. control',
                                 pCutoff = 1e-1,
                                 FCcutoff = 1.5,
                                 pointSize = 10,
                                 #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                 labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                 col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                 colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                 gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_svfvsm51, file="volc_svfvsm51.png", dpi = 300, width = 9, height = 9)

#L. crispatus vs M35
res_crispvsm35_sig <-read.csv("res_crispvsm35_sig.csv", header = T)

volc_crispvsm35 <- EnhancedVolcano(res_crispvsm35_sig,
                                 lab = res_crispvsm35_sig[,1],
                                 x = 'log2FoldChange',
                                 y = 'padj',
                                 xlab = bquote(~Log[2]~ "fold change"),
                                 title = 'L. crispatus vs. MVS035',
                                 #subtitle = 'GDM vs. control',
                                 pCutoff = 1e-1,
                                 FCcutoff = 1.5,
                                 pointSize = 10,
                                 #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                 labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                 col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                 colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                 gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_crispvsm35, file="volc_crispvsm35.png", dpi = 300, width = 9, height = 9)

#L. crispatus vs M51
res_crispvsm51_sig <-read.csv("res_crispvsm51_sig.csv", header = T)

volc_crispvsm51 <- EnhancedVolcano(res_crispvsm35_sig,
                                   lab = res_crispvsm51_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'L. crispauts vs MVS051',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 1e-1,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_crispvsm51, file="volc_crispvsm51.png", dpi = 300, width = 9, height = 9)

#L. crispatus vs L. iners
res_crispvsiners_sig <-read.csv("res_crispvsiners_sig.csv", header = T)

volc_crispvsiners <- EnhancedVolcano(res_crispvsiners_sig,
                                   lab = res_crispvsiners_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'L. crispauts vs L. iners',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 5e-2,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-20, 20), ylim = c(0, 5), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_crispvsiners, file="volc_crispvsiners.png", dpi = 300, width = 9, height = 9)

#L. crispatus vs Gardnerella
res_crispvsgv_sig <-read.csv("res_crispvsgv_sig.csv", header = T)

volc_crispvsgv <- EnhancedVolcano(res_crispvsgv_sig,
                                   lab = res_crispvsgv_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'L. crispauts vs G. vaginalis',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 5e-2,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-30, 30), ylim = c(0, 5), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_crispvsgv, file="volc_crispvsgv.png", dpi = 300, width = 9, height = 9)

#M35 vs m51
res_m51vsm35_sig <-read.csv("res_m51vsm35_sig.csv", header = T)

volc_m35vsm51 <- EnhancedVolcano(res_m51vsm35_sig,
                                   lab = res_m51vsm35_sig[,1],
                                   x = 'log2FoldChange',
                                   y = 'padj',
                                   xlab = bquote(~Log[2]~ "fold change"),
                                   title = 'MVS035 vs MVS051',
                                   #subtitle = 'GDM vs. control',
                                   pCutoff = 1e-1,
                                   FCcutoff = 1.5,
                                   pointSize = 10,
                                   #selectLab = c('c4BPB','TRHDE','GBA3','GMNC'),
                                   labSize = 9, legendLabSize = 28, axisLabSize = 28, shape = 18, 
                                   col=c('grey20', 'dodgerblue4', 'deepskyblue4', 'plum3'),
                                   colAlpha = 0.85,xlim = c(-35, 35), ylim = c(0, 10), drawConnectors = TRUE,
                                   gridlines.major = FALSE, gridlines.minor = FALSE, max.overlaps = Inf)

ggsave(volc_m35vsm51, file="volc_m35vsm51.png", dpi = 300, width = 9, height = 9)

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
BiocManager::install("org.Mm.eg.db", force = TRUE)
install.packages("tidyverse")
install.packages("enrichplot")


library(fgsea)
library(data.table)
library(ggplot2)
library(ReactomePA)
library(tidyr)
library(biomaRt)
library(DESeq2)
library(dplyr)
library(reshape2)
library(org.Mm.eg.db)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(AnnotationDbi)
library(tidyverse)
library(enrichplot)


browseVignettes("topGO")
browseVignettes("KEGGREST")
browseVignettes("fgsea")
browseVignettes("ReactomePA")

# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvscrisp_sig <- read.csv("res_svfvscrisp_sig.csv")
res_svfvscrisp_sig_tib <- as_tibble(res_svfvscrisp_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvscrisp_sig_tib2 <- res_svfvscrisp_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvscrisp_genes_ranks <- deframe(res_svfvscrisp_sig_tib2)
head(svfvscrisp_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvscrisp_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvscrisp_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvscrisp_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvscrisp_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvscrisp_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvscrisp_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvscrisp_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvscrisp_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvscrisp_hall_tidy <- fgsea_svfvscrisp_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvscrisp_reactome_tidy <- fgsea_svfvscrisp_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvscrisp_GO_tidy <- fgsea_svfvscrisp_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvscrisp_GO_BP_tidy <- fgsea_svfvscrisp_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvscrisp_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvscrisp_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvscrisp_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvscrisp_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvscrisp_hall_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvscrisp_hall_tidy_sig <- subset(fgsea_svfvscrisp_hall_tidy, padj < 0.05,)
fgsea_svfvscrisp_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvscrisp_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvscrisp_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvscrisp_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvscrisp_hall_tidy_sig$log10pval <- -log10(fgsea_svfvscrisp_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_hallmark_plot <-  ggplot(fgsea_svfvscrisp_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_hallmark_plot

ggsave(svfvscrisp_hallmark_plot, file="svfvscrisp_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvscrisp_hall_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvscrisp_hall_tidy$pathway <- str_replace_all(fgsea_svfvscrisp_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvscrisp_hall_plot_ns <- ggplot(fgsea_svfvscrisp_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. crispatus")

ggsave(svfvscrisp_hall_plot_ns, file="svfvscrisp_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvscrisp_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvscrisp_reactome_tidy_sig <- subset(fgsea_svfvscrisp_reactome_tidy, padj < 0.05,)
fgsea_svfvscrisp_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvscrisp_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvscrisp_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvscrisp_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvscrisp_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvscrisp_reactome_tidy_sig$padj)
fgsea_svfvscrisp_reactome_tidy_sig <- subset(fgsea_svfvscrisp_reactome_tidy_sig, NES < -1.5 | NES > 1.5)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_reactome_plot <- ggplot(fgsea_svfvscrisp_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_reactome_plot

ggsave(svfvscrisp_reactome_plot, file="svfvscrisp_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvscrisp_reactome_dot <- ggplot(fgsea_svfvscrisp_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvscrisp_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvscrisp_reactome_dot, file="svfvscrisp_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvscrisp_reactome_plot_ns <- ggplot(fgsea_svfvscrisp_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_reactome_plot_ns

#plotting GO findings 
fgsea_svfvscrisp_GO_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvscrisp_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. crispatus")


#Plotting only significant findings for GO BP 
fgsea_svfvscrisp_GO_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvscrisp_GO_tidy_sig <- subset(fgsea_svfvscrisp_GO_tidy, padj < 0.05,)
fgsea_svfvscrisp_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvscrisp_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvscrisp_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvscrisp_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvscrisp_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_GO_plot <- ggplot(fgsea_svfvscrisp_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_GO_plot

ggsave(svfvscrisp_GO_plot, file="svfvscrisp_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvscrisp_GO_sig_filter <- subset(fgsea_svfvscrisp_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvscrisp_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvscrisp_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvscrisp_GO_sig_filter$log10pval <- -log10(fgsea_svfvscrisp_GO_sig_filter$padj)
fgsea_svfvscrisp_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvscrisp_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_GO_plot_filt <- ggplot(fgsea_svfvscrisp_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_GO_plot_filt

ggsave(svfvscrisp_GO_plot_filt, file="svfvscrisp_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvscrisp_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvscrisp_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. crispatus")


#Plotting only significant findings for GO BP 
fgsea_svfvscrisp_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvscrisp_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvscrisp_GO_BP_tidy_sig <- subset(fgsea_svfvscrisp_GO_BP_tidy, padj < 0.05,)
fgsea_svfvscrisp_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvscrisp_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvscrisp_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvscrisp_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvscrisp_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_GO_BP_plot <- ggplot(fgsea_svfvscrisp_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_GO_BP_plot

ggsave(svfvscrisp_GO_BP_plot, file="svfvscrisp_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvscrisp_GO_BP_sig_filter <- subset(fgsea_svfvscrisp_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvscrisp_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvscrisp_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvscrisp_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvscrisp_GO_BP_sig_filter$padj)
fgsea_svfvscrisp_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvscrisp_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvscrisp_GO_BP_plot_filt <- ggplot(fgsea_svfvscrisp_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. crispatus")
svfvscrisp_GO_BP_plot_filt

ggsave(svfvscrisp_GO_BP_plot_filt, file="svfvscrisp_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs Gasseri%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsgass_sig <- read.csv("res_svfvsgass_sig.csv")
res_svfvsgass_sig_tib <- as_tibble(res_svfvsgass_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsgass_sig_tib2 <- res_svfvsgass_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsgass_genes_ranks <- deframe(res_svfvsgass_sig_tib2)
head(svfvsgass_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsgass_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsgass_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgass_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsgass_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgass_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsgass_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgass_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsgass_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsgass_hall_tidy <- fgsea_svfvsgass_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgass_reactome_tidy <- fgsea_svfvsgass_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsgass_GO_tidy <- fgsea_svfvsgass_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgass_GO_BP_tidy <- fgsea_svfvsgass_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsgass_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgass_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgass_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgass_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsgass_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgass_hall_tidy_sig <- subset(fgsea_svfvsgass_hall_tidy, padj < 0.05,)
fgsea_svfvsgass_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgass_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsgass_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgass_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgass_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsgass_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_hallmark_plot <-  ggplot(fgsea_svfvsgass_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_hallmark_plot

ggsave(svfvsgass_hallmark_plot, file="svfvsgass_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsgass_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgass_hall_tidy$pathway <- str_replace_all(fgsea_svfvsgass_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsgass_hall_plot_ns <- ggplot(fgsea_svfvsgass_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. gasseri")

ggsave(svfvsgass_hall_plot_ns, file="svfvsgass_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsgass_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgass_reactome_tidy_sig <- subset(fgsea_svfvsgass_reactome_tidy, padj < 0.05,)
fgsea_svfvsgass_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgass_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsgass_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgass_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgass_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsgass_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_reactome_plot <- ggplot(fgsea_svfvsgass_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_reactome_plot

ggsave(svfvsgass_reactome_plot, file="svfvsgass_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsgass_reactome_dot <- ggplot(fgsea_svfvsgass_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsgass_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsgass_reactome_dot, file="svfvsgass_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsgass_reactome_plot_ns <- ggplot(fgsea_svfvsgass_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsgass_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsgass_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. gasseri")


#Plotting only significant findings for GO
fgsea_svfvsgass_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgass_GO_tidy_sig <- subset(fgsea_svfvsgass_GO_tidy, padj < 0.05,)
fgsea_svfvsgass_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgass_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgass_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgass_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgass_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_GO_plot <- ggplot(fgsea_svfvsgass_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_GO_plot

ggsave(svfvsgass_GO_plot, file="svfvsgass_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgass_GO_sig_filter <- subset(fgsea_svfvsgass_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsgass_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsgass_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgass_GO_sig_filter$log10pval <- -log10(fgsea_svfvsgass_GO_sig_filter$padj)
fgsea_svfvsgass_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgass_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_GO_plot_filt <- ggplot(fgsea_svfvsgass_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_GO_plot_filt

ggsave(svfvsgass_GO_plot_filt, file="svfvsgass_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsgass_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsgass_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. gasseri")


#Plotting only significant findings for GO BP 
fgsea_svfvsgass_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgass_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgass_GO_BP_tidy_sig <- subset(fgsea_svfvsgass_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsgass_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgass_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgass_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgass_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgass_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_GO_BP_plot <- ggplot(fgsea_svfvsgass_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_GO_BP_plot

ggsave(svfvsgass_GO_BP_plot, file="svfvsgass_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgass_GO_BP_sig_filter <- subset(fgsea_svfvsgass_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsgass_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsgass_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgass_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsgass_GO_BP_sig_filter$padj)
fgsea_svfvsgass_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgass_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgass_GO_BP_plot_filt <- ggplot(fgsea_svfvsgass_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. gasseri")
svfvsgass_GO_BP_plot_filt

ggsave(svfvsgass_GO_BP_plot_filt, file="svfvsgass_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs Iners%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsiners_sig <- read.csv("res_svfvsiners_sig.csv")
res_svfvsiners_sig_tib <- as_tibble(res_svfvsiners_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsiners_sig_tib2 <- res_svfvsiners_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsiners_genes_ranks <- deframe(res_svfvsiners_sig_tib2)
head(svfvsiners_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsiners_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsiners_hall_tidy <- fgsea_svfvsiners_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsiners_reactome_tidy <- fgsea_svfvsiners_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsiners_GO_tidy <- fgsea_svfvsiners_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsiners_GO_BP_tidy <- fgsea_svfvsiners_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsiners_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_hall_tidy_sig <- subset(fgsea_svfvsiners_hall_tidy, padj < 0.05,)
fgsea_svfvsiners_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsiners_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsiners_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsiners_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_hallmark_plot <-  ggplot(fgsea_svfvsiners_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. iners")
svfvsiners_hallmark_plot

ggsave(svfvsiners_hallmark_plot, file="svfvsiners_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_hall_tidy$pathway <- str_replace_all(fgsea_svfvsiners_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsiners_hall_plot_ns <- ggplot(fgsea_svfvsiners_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. iners")

ggsave(svfvsiners_hall_plot_ns, file="svfvsiners_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsiners_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_reactome_tidy_sig <- subset(fgsea_svfvsiners_reactome_tidy, padj < 0.05,)
fgsea_svfvsiners_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsiners_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsiners_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsiners_reactome_tidy_sig$padj)
fgsea_svfvsiners_reactome_tidy_sig <- subset(fgsea_svfvsiners_reactome_tidy_sig, NES < -1.5 | NES > 1.5)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_reactome_plot <- ggplot(fgsea_svfvsiners_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. iners")
svfvsiners_reactome_plot

ggsave(svfvsiners_reactome_plot, file="svfvsiners_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsiners_reactome_dot <- ggplot(fgsea_svfvsiners_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsiners_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsiners_reactome_dot, file="svfvsiners_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsiners_reactome_plot_ns <- ggplot(fgsea_svfvsiners_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. iners")
svfvsiners_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsiners_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsiners_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. iners")


#Plotting only significant findings for GO
fgsea_svfvsiners_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_GO_tidy_sig <- subset(fgsea_svfvsiners_GO_tidy, padj < 0.05,)
fgsea_svfvsiners_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsiners_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_plot <- ggplot(fgsea_svfvsiners_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_plot

ggsave(svfvsiners_GO_plot, file="svfvsiners_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsiners_GO_sig_filter <- subset(fgsea_svfvsiners_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsiners_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsiners_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_sig_filter$log10pval <- -log10(fgsea_svfvsiners_GO_sig_filter$padj)
fgsea_svfvsiners_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsiners_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_plot_filt <- ggplot(fgsea_svfvsiners_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_plot_filt

ggsave(svfvsiners_GO_plot_filt, file="svfvsiners_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsiners_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsiners_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. iners")


#Plotting only significant findings for GO BP 
fgsea_svfvsiners_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_GO_BP_tidy_sig <- subset(fgsea_svfvsiners_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsiners_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsiners_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_BP_plot <- ggplot(fgsea_svfvsiners_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_BP_plot

ggsave(svfvsiners_GO_BP_plot, file="svfvsiners_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsiners_GO_BP_sig_filter <- subset(fgsea_svfvsiners_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsiners_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsiners_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsiners_GO_BP_sig_filter$padj)
fgsea_svfvsiners_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsiners_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_BP_plot_filt <- ggplot(fgsea_svfvsiners_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_BP_plot_filt

ggsave(svfvsiners_GO_BP_plot_filt, file="svfvsiners_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs Gardnerella%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsgv_sig <- read.csv("res_svfvsgv_sig.csv")
res_svfvsgv_sig_tib <- as_tibble(res_svfvsgv_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsgv_sig_tib2 <- res_svfvsgv_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsgv_genes_ranks <- deframe(res_svfvsgv_sig_tib2)
head(svfvsgv_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsgv_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgv_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgv_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgv_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsgv_hall_tidy <- fgsea_svfvsgv_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgv_reactome_tidy <- fgsea_svfvsgv_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsgv_GO_tidy <- fgsea_svfvsgv_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgv_GO_BP_tidy <- fgsea_svfvsgv_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsgv_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgv_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgv_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgv_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsgv_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgv_hall_tidy_sig <- subset(fgsea_svfvsgv_hall_tidy, padj < 0.05,)
fgsea_svfvsgv_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgv_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsgv_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgv_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgv_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsgv_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_hallmark_plot <-  ggplot(fgsea_svfvsgv_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_hallmark_plot

ggsave(svfvsgv_hallmark_plot, file="svfvsgv_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsgv_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgv_hall_tidy$pathway <- str_replace_all(fgsea_svfvsgv_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsgv_hall_plot_ns <- ggplot(fgsea_svfvsgv_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs G. vaginalis")

ggsave(svfvsgv_hall_plot_ns, file="svfvsgv_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsgv_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgv_reactome_tidy_sig <- subset(fgsea_svfvsgv_reactome_tidy, padj < 0.05,)
fgsea_svfvsgv_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgv_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsgv_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgv_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgv_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsgv_reactome_tidy_sig$padj)
fgsea_svfvsgv_reactome_tidy_sig <- subset(fgsea_svfvsgv_reactome_tidy_sig, NES < -1.4 | NES > 1.45)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_reactome_plot <- ggplot(fgsea_svfvsgv_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_reactome_plot

ggsave(svfvsgv_reactome_plot, file="svfvsgv_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsgv_reactome_dot <- ggplot(fgsea_svfvsgv_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsgv_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsgv_reactome_dot, file="svfvsgv_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsgv_reactome_plot_ns <- ggplot(fgsea_svfvsgv_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsgv_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsiners_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs G. vaginalis")


#Plotting only significant findings for GO
fgsea_svfvsgv_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgv_GO_tidy_sig <- subset(fgsea_svfvsgv_GO_tidy, padj < 0.05,)
fgsea_svfvsgv_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgv_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgv_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgv_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgv_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_GO_plot <- ggplot(fgsea_svfvsgv_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_GO_plot

ggsave(svfvsgv_GO_plot, file="svfvsgv_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgv_GO_sig_filter <- subset(fgsea_svfvsgv_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsgv_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsgv_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgv_GO_sig_filter$log10pval <- -log10(fgsea_svfvsgv_GO_sig_filter$padj)
fgsea_svfvsgv_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgv_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_GO_plot_filt <- ggplot(fgsea_svfvsgv_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_GO_plot_filt

ggsave(svfvsgv_GO_plot_filt, file="svfvsgv_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsgv_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsgv_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs G. vaginalis")


#Plotting only significant findings for GO BP 
fgsea_svfvsgv_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgv_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgv_GO_BP_tidy_sig <- subset(fgsea_svfvsgv_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsgv_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgv_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgv_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgv_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgv_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_GO_BP_plot <- ggplot(fgsea_svfvsgv_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_GO_BP_plot

ggsave(svfvsgv_GO_BP_plot, file="svfvsgv_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgv_GO_BP_sig_filter <- subset(fgsea_svfvsgv_GO_BP_tidy_sig, NES < -1.5 | NES > 1.5 )
fgsea_svfvsgv_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsgv_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgv_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsgv_GO_BP_sig_filter$padj)
fgsea_svfvsgv_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgv_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgv_GO_BP_plot_filt <- ggplot(fgsea_svfvsgv_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs G. vaginalis")
svfvsgv_GO_BP_plot_filt

ggsave(svfvsgv_GO_BP_plot_filt, file="svfvsgv_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs GBS%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsgbs_sig <- read.csv("res_svfvsgbs_sig.csv")
res_svfvsgbs_sig_tib <- as_tibble(res_svfvsgbs_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsgbs_sig_tib2 <- res_svfvsgbs_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsgbs_genes_ranks <- deframe(res_svfvsgbs_sig_tib2)
head(svfvsgbs_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsgbs_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsgbs_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgbs_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsgbs_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgbs_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsgbs_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsgbs_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsgbs_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsgbs_hall_tidy <- fgsea_svfvsgbs_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgbs_reactome_tidy <- fgsea_svfvsgbs_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsgbs_GO_tidy <- fgsea_svfvsgbs_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsgbs_GO_BP_tidy <- fgsea_svfvsgbs_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsgbs_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgbs_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgbs_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsgbs_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsgbs_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgbs_hall_tidy_sig <- subset(fgsea_svfvsgbs_hall_tidy, padj < 0.05,)
fgsea_svfvsgbs_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgbs_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsgbs_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgbs_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgbs_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsgbs_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_hallmark_plot <-  ggplot(fgsea_svfvsgbs_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_hallmark_plot

ggsave(svfvsgbs_hallmark_plot, file="svfvsgbs_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsgbs_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgbs_hall_tidy$pathway <- str_replace_all(fgsea_svfvsgbs_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsgbs_hall_plot_ns <- ggplot(fgsea_svfvsgbs_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs Group B Streptococcus")

ggsave(svfvsgbs_hall_plot_ns, file="svfvsgbs_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsgbs_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgbs_reactome_tidy_sig <- subset(fgsea_svfvsgbs_reactome_tidy, padj < 0.05,)
fgsea_svfvsgbs_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgbs_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsgbs_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgbs_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsgbs_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsgbs_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_reactome_plot <- ggplot(fgsea_svfvsgbs_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_reactome_plot

ggsave(svfvsgbs_reactome_plot, file="svfvsgbs_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsgbs_reactome_dot <- ggplot(fgsea_svfvsgbs_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsgbs_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsgbs_reactome_dot, file="svfvsgbs_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsgbs_reactome_plot_ns <- ggplot(fgsea_svfvsgbs_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsgbs_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsgbs_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs Group B Streptococcus")


#Plotting only significant findings for GO
fgsea_svfvsgbs_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgbs_GO_tidy_sig <- subset(fgsea_svfvsgbs_GO_tidy, padj < 0.05,)
fgsea_svfvsgbs_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgbs_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgbs_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgbs_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgbs_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_GO_plot <- ggplot(fgsea_svfvsgbs_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_GO_plot

ggsave(svfvsgbs_GO_plot, file="svfvsgbs_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgbs_GO_sig_filter <- subset(fgsea_svfvsgbs_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsgbs_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsgbs_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgbs_GO_sig_filter$log10pval <- -log10(fgsea_svfvsgbs_GO_sig_filter$padj)
fgsea_svfvsgbs_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgbs_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_GO_plot_filt <- ggplot(fgsea_svfvsgbs_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs Group D Streptococcus")
svfvsgbs_GO_plot_filt

ggsave(svfvsgbs_GO_plot_filt, file="svfvsgbs_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsgbs_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsgbs_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs Group B Streptococcus")


#Plotting only significant findings for GO BP 
fgsea_svfvsgbs_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsgbs_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsgbs_GO_BP_tidy_sig <- subset(fgsea_svfvsgbs_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsgbs_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsgbs_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgbs_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsgbs_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsgbs_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_GO_BP_plot <- ggplot(fgsea_svfvsgbs_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_GO_BP_plot

ggsave(svfvsgbs_GO_BP_plot, file="svfvsgbs_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsgbs_GO_BP_sig_filter <- subset(fgsea_svfvsgbs_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsgbs_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsgbs_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsgbs_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsgbs_GO_BP_sig_filter$padj)
fgsea_svfvsgbs_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsgbs_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsgbs_GO_BP_plot_filt <- ggplot(fgsea_svfvsgbs_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs Group B Streptococcus")
svfvsgbs_GO_BP_plot_filt

ggsave(svfvsgbs_GO_BP_plot_filt, file="svfvsgbs_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs Iners%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsiners_sig <- read.csv("res_svfvsiners_sig.csv")
res_svfvsiners_sig_tib <- as_tibble(res_svfvsiners_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsiners_sig_tib2 <- res_svfvsiners_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsiners_genes_ranks <- deframe(res_svfvsiners_sig_tib2)
head(svfvsiners_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsiners_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsiners_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsiners_hall_tidy <- fgsea_svfvsiners_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsiners_reactome_tidy <- fgsea_svfvsiners_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsiners_GO_tidy <- fgsea_svfvsiners_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsiners_GO_BP_tidy <- fgsea_svfvsiners_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsiners_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsiners_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_hall_tidy_sig <- subset(fgsea_svfvsiners_hall_tidy, padj < 0.05,)
fgsea_svfvsiners_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsiners_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsiners_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsiners_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_hallmark_plot <-  ggplot(fgsea_svfvsiners_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. iners")
svfvsiners_hallmark_plot

ggsave(svfvsiners_hallmark_plot, file="svfvsiners_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_hall_tidy$pathway <- str_replace_all(fgsea_svfvsiners_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsiners_hall_plot_ns <- ggplot(fgsea_svfvsiners_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs L. iners")

ggsave(svfvsiners_hall_plot_ns, file="svfvsiners_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsiners_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_reactome_tidy_sig <- subset(fgsea_svfvsiners_reactome_tidy, padj < 0.05,)
fgsea_svfvsiners_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsiners_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsiners_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsiners_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_reactome_plot <- ggplot(fgsea_svfvsiners_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. iners")
svfvsiners_reactome_plot

ggsave(svfvsiners_reactome_plot, file="svfvsiners_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsiners_reactome_dot <- ggplot(fgsea_svfvsiners_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsiners_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsiners_reactome_dot, file="svfvsiners_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsiners_reactome_plot_ns <- ggplot(fgsea_svfvsiners_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs L. iners")
svfvsiners_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsiners_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsiners_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. iners")


#Plotting only significant findings for GO
fgsea_svfvsiners_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_GO_tidy_sig <- subset(fgsea_svfvsiners_GO_tidy, padj < 0.05,)
fgsea_svfvsiners_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsiners_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_plot <- ggplot(fgsea_svfvsiners_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_plot

ggsave(svfvsiners_GO_plot, file="svfvsiners_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsiners_GO_sig_filter <- subset(fgsea_svfvsiners_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsiners_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsiners_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_sig_filter$log10pval <- -log10(fgsea_svfvsiners_GO_sig_filter$padj)
fgsea_svfvsiners_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsiners_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_plot_filt <- ggplot(fgsea_svfvsiners_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_plot_filt

ggsave(svfvsiners_GO_plot_filt, file="svfvsiners_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsiners_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsiners_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs L. iners")


#Plotting only significant findings for GO BP 
fgsea_svfvsiners_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsiners_GO_BP_tidy_sig <- subset(fgsea_svfvsiners_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsiners_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsiners_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsiners_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsiners_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_BP_plot <- ggplot(fgsea_svfvsiners_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_BP_plot

ggsave(svfvsiners_GO_BP_plot, file="svfvsiners_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsiners_GO_BP_sig_filter <- subset(fgsea_svfvsiners_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsiners_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsiners_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsiners_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsiners_GO_BP_sig_filter$padj)
fgsea_svfvsiners_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsiners_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsiners_GO_BP_plot_filt <- ggplot(fgsea_svfvsiners_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs L. iners")
svfvsiners_GO_BP_plot_filt

ggsave(svfvsiners_GO_BP_plot_filt, file="svfvsiners_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs UPEC%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsupec_sig <- read.csv("res_svfvsupec_sig.csv")
res_svfvsupec_sig_tib <- as_tibble(res_svfvsupec_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsupec_sig_tib2 <- res_svfvsupec_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsupec_genes_ranks <- deframe(res_svfvsupec_sig_tib2)
head(svfvsupec_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsupec_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsupec_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsupec_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsupec_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsupec_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsupec_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsupec_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsupec_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsupec_hall_tidy <- fgsea_svfvsupec_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsupec_reactome_tidy <- fgsea_svfvsupec_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsupec_GO_tidy <- fgsea_svfvsupec_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsupec_GO_BP_tidy <- fgsea_svfvsupec_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsupec_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsupec_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsupec_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsupec_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsupec_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsupec_hall_tidy_sig <- subset(fgsea_svfvsupec_hall_tidy, padj < 0.05,)
fgsea_svfvsupec_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsupec_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsupec_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsupec_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsupec_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsupec_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_hallmark_plot <-  ggplot(fgsea_svfvsupec_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs UPEC")
svfvsupec_hallmark_plot

ggsave(svfvsupec_hallmark_plot, file="svfvsupec_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsupec_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsupec_hall_tidy$pathway <- str_replace_all(fgsea_svfvsupec_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsupec_hall_plot_ns <- ggplot(fgsea_svfvsupec_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs UPEC")

ggsave(svfvsupec_hall_plot_ns, file="svfvsupec_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsupec_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsupec_reactome_tidy_sig <- subset(fgsea_svfvsupec_reactome_tidy, padj < 0.05,)
fgsea_svfvsupec_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsupec_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsupec_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsupec_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsupec_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsupec_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_reactome_plot <- ggplot(fgsea_svfvsupec_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs UPEC")
svfvsupec_reactome_plot

ggsave(svfvsupec_reactome_plot, file="svfvsupec_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsupec_reactome_dot <- ggplot(fgsea_svfvsupec_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsupec_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsupec_reactome_dot, file="svfvsupec_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsupec_reactome_plot_ns <- ggplot(fgsea_svfvsupec_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs UPEC")
svfvsupec_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsupec_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsupec_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs UPEC")


#Plotting only significant findings for GO
fgsea_svfvsupec_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsupec_GO_tidy_sig <- subset(fgsea_svfvsupec_GO_tidy, padj < 0.05,)
fgsea_svfvsupec_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsupec_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsupec_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsupec_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsupec_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_GO_plot <- ggplot(fgsea_svfvsupec_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs UPEC")
svfvsupec_GO_plot

ggsave(svfvsupec_GO_plot, file="svfvsupec_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsupec_GO_sig_filter <- subset(fgsea_svfvsupec_GO_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsupec_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsupec_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsupec_GO_sig_filter$log10pval <- -log10(fgsea_svfvsupec_GO_sig_filter$padj)
fgsea_svfvsupec_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsupec_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_GO_plot_filt <- ggplot(fgsea_svfvsupec_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs UPEC")
svfvsupec_GO_plot_filt

ggsave(svfvsupec_GO_plot_filt, file="svfvsupec_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsupec_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsupec_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs UPEC")


#Plotting only significant findings for GO BP 
fgsea_svfvsupec_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsupec_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsupec_GO_BP_tidy_sig <- subset(fgsea_svfvsupec_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsupec_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsupec_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsupec_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsupec_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsupec_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_GO_BP_plot <- ggplot(fgsea_svfvsupec_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs UPEC")
svfvsupec_GO_BP_plot

ggsave(svfvsupec_GO_BP_plot, file="svfvsupec_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsupec_GO_BP_sig_filter <- subset(fgsea_svfvsupec_GO_BP_tidy_sig, NES < -1.6 | NES > 1.6 )
fgsea_svfvsupec_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsupec_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsupec_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsupec_GO_BP_sig_filter$padj)
fgsea_svfvsupec_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsupec_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsupec_GO_BP_plot_filt <- ggplot(fgsea_svfvsupec_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs UPEC")
svfvsupec_GO_BP_plot_filt

ggsave(svfvsupec_GO_BP_plot_filt, file="svfvsupec_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs MVS035%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsm35_sig <- read.csv("res_svfvsm35_sig.csv")
res_svfvsm35_sig_tib <- as_tibble(res_svfvsm35_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsm35_sig_tib2 <- res_svfvsm35_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsm35_genes_ranks <- deframe(res_svfvsm35_sig_tib2)
head(svfvsm35_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsm35_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsm35_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm35_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsm35_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm35_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsm35_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm35_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsm35_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsm35_hall_tidy <- fgsea_svfvsm35_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsm35_reactome_tidy <- fgsea_svfvsm35_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsm35_GO_tidy <- fgsea_svfvsm35_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsm35_GO_BP_tidy <- fgsea_svfvsm35_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsm35_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm35_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm35_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm35_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsm35_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm35_hall_tidy_sig <- subset(fgsea_svfvsm35_hall_tidy, padj < 0.05,)
fgsea_svfvsm35_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm35_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsm35_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm35_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsm35_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsm35_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_hallmark_plot <-  ggplot(fgsea_svfvsm35_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs MVS035")
svfvsm35_hallmark_plot

ggsave(svfvsm35_hallmark_plot, file="svfvsm35_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsm35_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm35_hall_tidy$pathway <- str_replace_all(fgsea_svfvsm35_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsm35_hall_plot_ns <- ggplot(fgsea_svfvsm35_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs MVS035")

ggsave(svfvsm35_hall_plot_ns, file="svfvsm35_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsm35_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm35_reactome_tidy_sig <- subset(fgsea_svfvsm35_reactome_tidy, padj < 0.05,)
fgsea_svfvsm35_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm35_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsm35_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm35_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsm35_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsm35_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_reactome_plot <- ggplot(fgsea_svfvsm35_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs MVS035")
svfvsm35_reactome_plot

ggsave(svfvsm35_reactome_plot, file="svfvsm35_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsm35_reactome_dot <- ggplot(fgsea_svfvsm35_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsm35_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsm35_reactome_dot, file="svfvsm35_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsm35_reactome_plot_ns <- ggplot(fgsea_svfvsm35_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs MVS035")
svfvsm35_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsm35_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsm35_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs MVS035")


#Plotting only significant findings for GO
fgsea_svfvsm35_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm35_GO_tidy_sig <- subset(fgsea_svfvsm35_GO_tidy, padj < 0.05,)
fgsea_svfvsm35_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm35_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm35_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm35_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsm35_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_GO_plot <- ggplot(fgsea_svfvsm35_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS035")
svfvsm35_GO_plot

ggsave(svfvsm35_GO_plot, file="svfvsm35_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsm35_GO_sig_filter <- subset(fgsea_svfvsm35_GO_tidy_sig, NES < -1.7 | NES > 1.7 )
fgsea_svfvsm35_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsm35_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm35_GO_sig_filter$log10pval <- -log10(fgsea_svfvsm35_GO_sig_filter$padj)
fgsea_svfvsm35_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsm35_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_GO_plot_filt <- ggplot(fgsea_svfvsm35_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS035")
svfvsm35_GO_plot_filt

ggsave(svfvsm35_GO_plot_filt, file="svfvsm35_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsm35_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsm35_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs MVS035")


#Plotting only significant findings for GO BP 
fgsea_svfvsm35_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsm35_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm35_GO_BP_tidy_sig <- subset(fgsea_svfvsm35_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsm35_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm35_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm35_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm35_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsm35_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_GO_BP_plot <- ggplot(fgsea_svfvsm35_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS035")
svfvsm35_GO_BP_plot

ggsave(svfvsm35_GO_BP_plot, file="svfvsm35_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsm35_GO_BP_sig_filter <- subset(fgsea_svfvsm35_GO_BP_tidy_sig, NES < -1.7 | NES > 1.7 )
fgsea_svfvsm35_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsm35_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm35_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsm35_GO_BP_sig_filter$padj)
fgsea_svfvsm35_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsm35_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm35_GO_BP_plot_filt <- ggplot(fgsea_svfvsm35_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS035")
svfvsm35_GO_BP_plot_filt

ggsave(svfvsm35_GO_BP_plot_filt, file="svfvsm35_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SVF vs MVS051%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_svfvsm51_sig <- read.csv("res_svfvsm51_sig.csv")
res_svfvsm51_sig_tib <- as_tibble(res_svfvsm51_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_svfvsm51_sig_tib2 <- res_svfvsm51_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
svfvsm51_genes_ranks <- deframe(res_svfvsm51_sig_tib2)
head(svfvsm51_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")
pathways.reactome <- gmtPathways("c2.cp.reactome.v2023.2.Hs.symbols.gmt")
pathways.GO <- gmtPathways("c5.go.v2023.2.Hs.symbols.gmt")
pathways.GO.bp <- gmtPathways("c5.go.bp.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_svfvsm51_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=svfvsm51_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm51_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=svfvsm51_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm51_GO <- fgseaMultilevel(pathways=pathways.GO, stats=svfvsm51_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_svfvsm51_GO_BP <- fgseaMultilevel(pathways=pathways.GO.bp, stats=svfvsm51_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)


#tidy the results
fgsea_svfvsm51_hall_tidy <- fgsea_svfvsm51_hall %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsm51_reactome_tidy <- fgsea_svfvsm51_reactome %>%
  as_tibble() %>%
  na.omit() %>%
  arrange(desc(NES))

fgsea_svfvsm51_GO_tidy <- fgsea_svfvsm51_GO %>%
  as_tibble() %>%
  arrange(desc(NES))

fgsea_svfvsm51_GO_BP_tidy <- fgsea_svfvsm51_GO_BP %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_svfvsm51_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm51_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm51_GO_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

fgsea_svfvsm51_GO_BP_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_svfvsm51_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm51_hall_tidy_sig <- subset(fgsea_svfvsm51_hall_tidy, padj < 0.05,)
fgsea_svfvsm51_hall_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm51_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_svfvsm51_hall_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm51_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsm51_hall_tidy_sig$log10pval <- -log10(fgsea_svfvsm51_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_hallmark_plot <-  ggplot(fgsea_svfvsm51_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs MVS051")
svfvsm51_hallmark_plot

ggsave(svfvsm51_hallmark_plot, file="svfvsm51_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_svfvsm51_hall_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm51_hall_tidy$pathway <- str_replace_all(fgsea_svfvsm51_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
svfvsm51_hall_plot_ns <- ggplot(fgsea_svfvsm51_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: SVF vs MVS051")

ggsave(svfvsm51_hall_plot_ns, file="svfvsm51_hall_plot_ns.png", width = 12, height = 10, dpi = 300)


#Plotting reactome findings 
fgsea_svfvsm51_reactome_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm51_reactome_tidy_sig <- subset(fgsea_svfvsm51_reactome_tidy, padj < 0.05,)
fgsea_svfvsm51_reactome_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm51_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_svfvsm51_reactome_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm51_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_svfvsm51_reactome_tidy_sig$log10pval <- -log10(fgsea_svfvsm51_reactome_tidy_sig$padj)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_reactome_plot <- ggplot(fgsea_svfvsm51_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs MVS051")
svfvsm51_reactome_plot

ggsave(svfvsm51_reactome_plot, file="svfvsm51_reactome_plot.png", width = 12, height = 10, dpi = 300)

#dot plot 
svfvsm51_reactome_dot <- ggplot(fgsea_svfvsm51_reactome_tidy_sig %>% mutate(padj = -log10(padj)), aes(x=NES, y=pathway, size=padj)) +
  scale_size(range = c(5, 8)) + geom_point(color="lightsteelblue3") + facet_grid(~NES_sig,scales="free_x", space="free_y", shrink = TRUE) + theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
                                                                                                                                                  strip.text.x = element_text(size = 14), plot.margin = margin(0.0001, 0.0001, 0.0001, 0.0001, "cm"), legend.text=element_text(size=10)) + labs(padj = "-log10(padj)")
svfvsm51_reactome_dot + labs(size = "-log10(padj)") 

ggsave(svfvsm51_reactome_dot, file="svfvsm51_reactome_dot.png", width =15, height = 20, dpi = 1200)

#Another bar plot, of all reactome pathways 
svfvsm51_reactome_plot_ns <- ggplot(fgsea_svfvsm51_reactome_tidy, aes(reorder(pathway, padj), NES, fill = padj)) +
  geom_col() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: SVF vs MVS051")
svfvsm51_reactome_plot_ns

#plotting GO findings 
fgsea_svfvsm51_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsiners_GO_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsm51_GO_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs MVS051")


#Plotting only significant findings for GO
fgsea_svfvsm51_GO_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_GO_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm51_GO_tidy_sig <- subset(fgsea_svfvsm51_GO_tidy, padj < 0.05,)
fgsea_svfvsm51_GO_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm51_GO_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm51_GO_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm51_GO_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsm51_GO_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_GO_plot <- ggplot(fgsea_svfvsm51_GO_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS051")
svfvsm51_GO_plot

ggsave(svfvsm51_GO_plot, file="svfvsm51_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsm51_GO_sig_filter <- subset(fgsea_svfvsm51_GO_tidy_sig, NES < -1.7 | NES > 1.7 )
fgsea_svfvsm51_GO_sig_filter$pathway <- str_replace_all(fgsea_svfvsm51_GO_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm51_GO_sig_filter$log10pval <- -log10(fgsea_svfvsm51_GO_sig_filter$padj)
fgsea_svfvsm51_GO_sig_filter$leadingedgecount <- lengths(fgsea_svfvsm51_GO_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_GO_plot_filt <- ggplot(fgsea_svfvsm51_GO_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS051")
svfvsm51_GO_plot_filt

ggsave(svfvsm51_GO_plot_filt, file="svfvsm51_GO_plot_filt.png", width = 12, height = 12, dpi = 300)

#plotting GO BP findings 
fgsea_svfvsm51_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
ggplot(fgsea_svfvsm51_GO_BP_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO BP pathways Enrichment Score: SVF vs MVS051")


#Plotting only significant findings for GO BP 
fgsea_svfvsm51_GO_BP_tidy$adjPvalue <- ifelse(fgsea_svfvsm51_GO_BP_tidy$padj <= 0.05, "significant", "not significant")
fgsea_svfvsm51_GO_BP_tidy_sig <- subset(fgsea_svfvsm51_GO_BP_tidy, padj < 0.05,)
fgsea_svfvsm51_GO_BP_tidy_sig$pathway <- str_replace_all(fgsea_svfvsm51_GO_BP_tidy_sig$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm51_GO_BP_tidy_sig$NES_sig <- ifelse(fgsea_svfvsm51_GO_BP_tidy_sig$NES <= 1, "Downregulated", "Upregulated")

ggplot(fgsea_svfvsm51_GO_BP_tidy_sig, aes(x=NES, y=pathway, size=size, color=padj)) + 
  geom_point(alpha=0.7) + facet_grid(~NES_sig,scales='free')  

#barplot
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_GO_BP_plot <- ggplot(fgsea_svfvsm51_GO_BP_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS051")
svfvsm51_GO_BP_plot

ggsave(svfvsm51_GO_BP_plot, file="svfvsm51_GO_plot.png", width = 12, height = 16, dpi = 300)


#plotting pathways with NES >1.5 or <-1.5 
fgsea_svfvsm51_GO_BP_sig_filter <- subset(fgsea_svfvsm51_GO_BP_tidy_sig, NES < -1.7 | NES > 1.7 )
fgsea_svfvsm51_GO_BP_sig_filter$pathway <- str_replace_all(fgsea_svfvsm51_GO_BP_sig_filter$pathway, c("GOBP"="", "_"=" "))
fgsea_svfvsm51_GO_BP_sig_filter$log10pval <- -log10(fgsea_svfvsm51_GO_BP_sig_filter$padj)
fgsea_svfvsm51_GO_BP_sig_filter$leadingedgecount <- lengths(fgsea_svfvsm51_GO_BP_sig_filter$leadingEdge)

cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
svfvsm51_GO_BP_plot_filt <- ggplot(fgsea_svfvsm51_GO_BP_sig_filter, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="GO Biological pathways Enrichment Score: SVF vs MVS051")
svfvsm51_GO_BP_plot_filt

ggsave(svfvsm35_GO_BP_plot_filt, file="svfvsm51_GO_BP_plot_filt.png", width = 12, height = 12, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% L. crispatus vs L. iners %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_crispvsiners_sig <- read.csv("res_crispvsiners_sig.csv")
res_crispvsiners_sig_tib <- as_tibble(res_crispvsiners_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_crispvsiners_sig_tib2 <- res_crispvsiners_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
crispvsiners_genes_ranks <- deframe(res_crispvsiners_sig_tib2)
head(crispvsiners_genes_ranks, 100)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_crispvsiners_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=crispvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_crispvsiners_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=crispvsiners_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)

#tidy the results
fgsea_crispvsiners_hall_tidy <- fgsea_crispvsiners_hall %>%
  as_tibble() %>%
  arrange(desc(NES))
fgsea_crispvsiners_reactome_tidy <- fgsea_crispvsiners_reactome %>%
  as_tibble() %>%
  arrange(desc(NES))

#show in table 
fgsea_crispvsiners_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()
fgsea_crispvsiners_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_crispvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_crispvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsiners_hall_tidy_sig <- subset(fgsea_crispvsiners_hall_tidy, padj < 0.05,)
fgsea_crispvsiners_hall_tidy_sig$pathway <- str_replace_all(fgsea_crispvsiners_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_crispvsiners_hall_tidy_sig$NES_sig <- ifelse(fgsea_crispvsiners_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_crispvsiners_hall_tidy_sig$log10pval <- -log10(fgsea_crispvsiners_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
crispvsiners_hallmark_plot <-  ggplot(fgsea_crispvsiners_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: L. crispatus vs L. iners")
crispvsiners_hallmark_plot

ggsave(crispvsiners_hallmark_plot, file="crispvsiners_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_crispvsiners_hall_tidy$adjPvalue <- ifelse(fgsea_crispvsiners_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsiners_hall_tidy$pathway <- str_replace_all(fgsea_crispvsiners_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
crispvsiners_hall_plot_ns <- ggplot(fgsea_crispvsiners_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: L. crispatus vs L. iners")

ggsave(crispvsiners_hall_plot_ns, file="crispvsiners_hall_plot_ns.png", width = 12, height = 10, dpi = 300)

#Plotting reactome findings 
fgsea_crispvsiners_reactome_tidy$adjPvalue <- ifelse(fgsea_crispvsiners_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsiners_reactome_tidy_sig <- subset(fgsea_crispvsiners_reactome_tidy, padj < 0.05,)
fgsea_crispvsiners_reactome_tidy_sig$pathway <- str_replace_all(fgsea_crispvsiners_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_crispvsiners_reactome_tidy_sig$NES_sig <- ifelse(fgsea_crispvsiners_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_crispvsiners_reactome_tidy_sig$log10pval <- -log10(fgsea_crispvsiners_reactome_tidy_sig$padj)
fgsea_crispvsiners_reactome_tidy_sig <- subset(fgsea_crispvsiners_reactome_tidy_sig, NES < -1.4| NES > 1.4)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
crispvsiners_reactome_plot <- ggplot(fgsea_crispvsiners_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: L. crispatus vs L. iners")
crispvsiners_reactome_plot

ggsave(crispvsiners_reactome_plot, file="crispvsiners_reactome_plot.png", width = 12, height = 10, dpi = 300)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% L. crispatus vs G. vaginalis %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Map Ensembl gene IDs to the symbol. First, create a mapping table.
res_crispvsgv_sig <- read.csv("res_crispvsgv_sig.csv")
res_crispvsgv_sig_tib <- as_tibble(res_crispvsgv_sig)

# remove the NAs, averaging statistics for a multi-hit symbol
res_crispvsgv_sig_tib2 <- res_crispvsgv_sig_tib %>% 
  dplyr::select(X, stat) %>% 
  na.omit() %>% 
  distinct() %>% 
  group_by(X) %>% 
  summarize(stat=mean(stat))

# creating  a named vector [ranked genes]
crispvsgv_genes_ranks <- deframe(res_crispvsgv_sig_tib2)
head(crispvsgv_genes_ranks, 20)

# Load the pathway (gene set) into a named list
# downloaded mysigdb were located in my "~" directory:
pathways.hallmark <- gmtPathways("h.all.v2023.2.Hs.symbols.gmt")

pathways.hallmark %>% 
  head() %>% 
  lapply(head)

#fgsea analysis and results
fgsea_crispvsgv_hall <- fgseaMultilevel(pathways=pathways.hallmark, stats=crispvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)
fgsea_crispvsgv_reactome <- fgseaMultilevel(pathways=pathways.reactome, stats=crispvsgv_genes_ranks, minSize=15, maxSize=500, nPermSimple = 10000)

#tidy the results
fgsea_crispvsgv_hall_tidy <- fgsea_crispvsgv_hall %>%
  as_tibble() %>%
  arrange(desc(NES))
fgsea_crispvsgv_reactome_tidy <- fgsea_crispvsgv_reactome %>%
  as_tibble() %>%
  arrange(desc(NES))
#show in table 
fgsea_crispvsgv_hall_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()
fgsea_crispvsgv_reactome_tidy %>% 
  dplyr::select(-leadingEdge, -ES) %>% 
  arrange(padj) %>% 
  DT::datatable()

#plotting hallmark pathway findings 
fgsea_crispvsgv_hall_tidy$adjPvalue <- ifelse(fgsea_crispvsgv_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsgv_hall_tidy_sig <- subset(fgsea_crispvsgv_hall_tidy, padj < 0.05,)
fgsea_crispvsgv_hall_tidy_sig$pathway <- str_replace_all(fgsea_crispvsgv_hall_tidy_sig$pathway, c("HALLMARK"="", "_"=" "))
fgsea_crispvsgv_hall_tidy_sig$NES_sig <- ifelse(fgsea_crispvsgv_hall_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_crispvsgv_hall_tidy_sig$log10pval <- -log10(fgsea_crispvsgv_hall_tidy_sig$padj)

#bar plot of significant hallmark pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
crispvsgv_hallmark_plot <-  ggplot(fgsea_crispvsgv_hall_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 80), axis.text.y = element_text(size = 60, face = "bold"), legend.text=element_text(size = 24),
        legend.title=element_blank(), panel.background = element_blank(), 
        panel.border = element_rect(color = 'black', fill= NA, size = 3)) +
  coord_flip() + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: L. crispatus vs G. vaginalis")
crispvsgv_hallmark_plot

ggsave(crispvsgv_hallmark_plot, file="crispvsgv_hall_plot.png", width = 28, height = 24, dpi = 300)


#hallmark pathways significant and NS barplot 
fgsea_crispvsgv_hall_tidy$adjPvalue <- ifelse(fgsea_crispvsgv_hall_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsgv_hall_tidy$pathway <- str_replace_all(fgsea_crispvsgv_hall_tidy$pathway, c("HALLMARK"="", "_"=" "))
cols <- c("not significant" = "grey", "significant" = "lightsteelblue3")
crispvsgv_hall_plot_ns <- ggplot(fgsea_crispvsgv_hall_tidy, aes(reorder(pathway, NES), NES, fill = adjPvalue)) +
  geom_col() +
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  coord_flip() +
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Hallmark pathways Enrichment Score: L. crispatus vs G. vaginalis")

ggsave(crispvsgv_hall_plot_ns, file="crispvsgv_hall_plot_ns.png", width = 12, height = 10, dpi = 300)

#Plotting reactome findings 
fgsea_crispvsgv_reactome_tidy$adjPvalue <- ifelse(fgsea_crispvsgv_reactome_tidy$padj <= 0.05, "significant", "not significant")
fgsea_crispvsgv_reactome_tidy_sig <- subset(fgsea_crispvsgv_reactome_tidy, padj < 0.05,)
fgsea_crispvsgv_reactome_tidy_sig$pathway <- str_replace_all(fgsea_crispvsgv_reactome_tidy_sig$pathway, c("REACTOME"="", "_"=" "))
fgsea_crispvsgv_reactome_tidy_sig$NES_sig <- ifelse(fgsea_crispvsgv_reactome_tidy_sig$NES <= 1, "Downregulated", "Upregulated")
fgsea_crispvsgv_reactome_tidy_sig$log10pval <- -log10(fgsea_crispvsgv_reactome_tidy_sig$padj)
fgsea_crispvsgv_reactome_tidy_sig <- subset(fgsea_crispvsgv_reactome_tidy_sig, NES < -1.4| NES > 1.4)

#bar plot of significant reactome pathways 
cols <- c("Downregulated" = "darkred", "Upregulated" = "lightblue4")
crispvsgv_reactome_plot <- ggplot(fgsea_crispvsgv_reactome_tidy_sig, aes(reorder(pathway, NES), NES, fill = NES_sig)) +
  geom_col() + coord_flip() + 
  scale_fill_manual(values = cols) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.title=element_blank()) + 
  labs(x="Pathway", y="Normalized Enrichment Score",
       title="Reactome pathways Enrichment Score: L. crispatus vs G. vaginalis")
crispvsgv_reactome_plot

ggsave(crispvsgv_reactome_plot, file="crispvsgv_reactome_plot.png", width = 12, height = 10, dpi = 300)

#Fold change comparisons for Bacterial treatments plotted as PCA
veo_fold <- read.csv("veo_fold.csv", header = T, row.names = "Gene_name")
veo_fold <- as.data.frame(veo_fold)
veo_fold_pca <- plotMDS(veo_fold)
pca_res <- prcomp(t(veo_fold), scale. = FALSE)
var_explained <- pca_res$sdev^2 / sum(pca_res$sdev^2) * 100
pc1_var <- round(var_explained[1], 1)
pc2_var <- round(var_explained[2], 1)
print(round(var_explained, 2))

#activate environment
module load anaconda3 
source activate /envs/qiime2-amplicon-2024.2 
module unload anaconda3

#importing demultiplexed reads
qiime tools import \
--type 'SampleData[SequencesWithQuality]' \
--input-path MBRA_manifest.txt \
--output-path single-end-demux_MBRA.qza \
--input-format SingleEndFastqManifestPhred33V2

mkdir repseqs
mkdir output
mkdir tables

qiime dada2 denoise-ccs \
--i-demultiplexed-seqs single-end-demux_MBRA.qza \
--p-front AGRGTTTGATCMTGGCTCAG \
--p-adapter GGGTTACCTTGTTACGACTT \
--p-max-mismatch 2 \
--p-indels FALSE \
--p-trunc-len 0 \
--p-trim-left 0 \
--p-max-ee 2 \
--p-trunc-q 2 \
--p-min-len 1000 \
--p-max-len 1600 \
--p-pooling-method independent \
--p-chimera-method consensus \
--p-min-fold-parent-over-abundance 3.5 \
--p-allow-one-off FALSE \
--p-n-threads 1 \
--p-n-reads-learn 1000000 \
--p-hashed-feature-ids TRUE \
--o-table tables/TPS_run4-feature-table.qza \
--o-representative-sequences repseqs/MBRA_rep-seqs.qza \
--o-denoising-stats output/MBRA_denoising-stats \
--verbose


mkdir visualization
mkdir exported

qiime feature-table tabulate-seqs \
--i-data repseqs/MBRA_rep-seqs.qza \
--o-visualization visualization/MBRA_rep-seqs.qzv

qiime tools export \
--input-path tables/MBRA_feature-table.qza \
--output-path exported/MBRA_feature-table.qzv

qiime tools export \
--input-path repseqs/MBRA_rep-seqs.qza \
--output-path exported/MBRA_rep-seqs.qzv

qiime metadata tabulate \
--m-input-file output/MBRA_denoising-stats.qza \
--o-visualization output/MBRA_denoising-stats.qzv

qiime greengenes2 taxonomy-from-table \
--i-reference-taxonomy greengenes2/2022.10.taxonomy.md5.nwk.qza \
--i-table SO_tables/MBRA_feattable_gg2.qza \
--o-classification tables/MBRA_gg2.tabletaxonomymd5.qza

qiime feature-table tabulate-seqs \
--i-data repseqs/MBRA_repseqs_gg2.qza \
--o-visualization visualization/MBRA_repseqs_gg2.qzv

qiime metadata tabulate \
--m-input-file tables/MBRA_gg2.tabletaxonomymd5.qza \
--o-visualization visualization/MBRA_gg2.tabletaxonomymd5.qzv

##EXPORTING##
qiime tools export \
--input-path tables/MBRA_feattable_gg2.qza \
--output-path exported/MBRA_feattable_gg2

qiime tools export \
--input-path repseqs/MBRA_repseqs_gg2.qza \
--output-path exported/MBRA_repseqs_gg2

qiime tools export \
--input-path tables/MBRA_gg2.tabletaxonomymd5.qza \
--output-path exported/MBRA_gg2.tabletaxonomymd5
qiime tools export \
--input-path tables/MBRA_feattable_gg2.qza \
--output-path exported/MBRA_feattable_gg2

#OTU table - OVERALL peek into table to see what taxa are in blanks and may need removal
biom convert -i exported/MBRA_feattable_gg2/feature-table.biom -o exported/MBRA_feattable_gg2/OTU_table.txt --to-tsv --header-key taxonomy

#This command gives you information about the feature table you made
qiime feature-table summarize \
--i-table tables/MBRA_feattable_gg2.qza \
--o-visualization visualization/MBRA_gg2.qzv \
--m-sample-metadata-file MBRA_metadata.txt

##Decontaminating reads

mkdir phyloseq

#first export necessary qza files into folder phyloseq
qiime tools export \
--input-path tables/MBRA_feattable_gg2.qza \
--output-path phyloseq/feattable

qiime tools export \
--input-path tables/MBRA_gg2.tabletaxonomymd5.qza \
--output-path phyloseq/taxonomy

#convert header of taxonomy file to the proper format so it can be merged with biom file
sed 's/Feature ID/#OTUID/' phyloseq/taxonomy/taxonomy.tsv | sed 's/Taxon/taxonomy/' | sed 's/Confidence/confidence/' > phyloseq/biom-taxonomy.tsv

#merge taxonomy with biom file
biom add-metadata \
--input-fp exported/MBRA_feattable_gg2/feature-table.biom \
--output-fp phyloseq/taxa_table.biom \
--observation-metadata-fp phyloseq/biom-taxonomy.tsv \
--sc-separated taxonomy

#convert the biom file from hd5 format to json format so that phyloseq can read it
#also make sure to give it a table type of "OTU table," which will put that distinction in the header of the file. Phyloseq needs to see that in the file to import it.
biom convert -i phyloseq/taxa_table.biom --to-json -o phyloseq/taxa_table.json.biom --table-type "OTU table"

#############switch to R###############
#done using R, so switch to an R environment to continue in cluster or download files to run in R studio on desktop
#############switch to R###############
#using R, so switch to an R environment to continue in cluster or download files to run in R studio on desktop
#files needed if running on desktop: 
#1) /exported/MBRA_feattable_gg2/OTU_table.txt
#2) /phyloseq/biom-taxonomy.tsv

#turn all text files into .csv

#edit OTU_table in excel
#delete first row that says "Constructed from biom file"
#delete last column that says "taxonomy"
#transpose OTU table and change first col title to "sample_name"
#add prefix "ID_" to any ASV identifiers that start with numbers so they can be paired later (do this for both OTU_table and biom-taxonomy files)
#convert hyphens to periods 
#edit biom-taxonomy file in excel
#rename first column from #OTUID to FEature_ID
#add prefix "ID_" to any ASV identifiers that start with numbers so they can be paired later (do this for both OTU_table and biom-taxonomy files)
#convert hyphens to periods 
#Add feature table read with feature IDs and not taxonomy names

#make sure metadata has column "Sample_or_Control" and indicate Control or True Sample

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("phyloseq")
BiocManager::install("decontam")

library(phyloseq)
library(decontam)
library(ggplot2)

#upload the matrix into phyloseq format
#transpose OTU table and change first col title to "sample_name"
#make sure "taxonomy" column (now last row) is deleted
#Go in and add prefix "ID_" to all feature ID names in the taxonomy file and in the OTU tables if any taxonomic identifiers start with numbers. This way they can be matched later for taxa removal or merging
#convert hyphens to periods 
#Add feature table read with feature IDs and not taxonomy names
#add col in metadata "Sample_or_Control" and indicate Control or True Sample
#rename #OUTID to Feature_ID in the taxonomy file

tFeatureTable <- read.csv("OTU_table.csv", header=TRUE, sep = ",", row.names="sample_name")

#pull taxonomy file from phyloseq/biom-taxonomy.tsv and make into a csv
#phyloseq converts "-" to periods, so need to replace characters in original Taxonomy_IDs file prior to import
#rename #OUTID to Feature_ID in the taxonomy file
taxonomy <- read.csv("biom-taxonomy.csv", header=TRUE, sep = ",", row.names="Feature_ID")

tTaxonomy <- t(taxonomy)

#add column in metadata "Sample_or_Control" and indicate Control or True Sample
metadata <- read.csv("MBRA_metadata.csv", header=TRUE, sep = ",", row.names="id")

dir.create("decontam_items_final")
setwd("decontam_items_final")
OTUfilt = phyloseq(otu_table(tFeatureTable,taxa_are_rows = FALSE), sample_data(metadata))
OTUdecontam = phyloseq(otu_table(tFeatureTable,taxa_are_rows = FALSE))

head(sample_data(OTUfilt))

dffilt <- as.data.frame(sample_data(OTUfilt)) # Put sample_data into a ggplot-friendly data.frame
dffilt$LibrarySize <- sample_sums(OTUfilt)
dffilt <- dffilt[order(dffilt$LibrarySize),]
dffilt$Index <- seq(nrow(dffilt))
ggplot(data=dffilt, aes(x=Index, y=LibrarySize, color=Sample_or_Control)) + geom_point()

sample_data(OTUfilt)$is.neg <- sample_data(OTUfilt)$Sample_or_Control == "control"

# Make phyloseq object of presence-absence in negative controls and true samples
OTUfilt.pa <- transform_sample_counts(OTUfilt, function(abund) 1*(abund>0))
OTUfilt.pa.neg <- prune_samples(sample_data(OTUfilt.pa)$Sample_or_Control == "control", OTUfilt.pa)
OTUfilt.pa.pos <- prune_samples(sample_data(OTUfilt.pa)$Sample_or_Control == "sample", OTUfilt.pa)

contamdffilt.prev <- isContaminant(OTUfilt, method="prevalence", neg="is.neg")
table(contamdffilt.prev$contaminant)
#FALSE 391, TRUE 11
head(which(contamdffilt.prev$contaminant))
# Make data.frame of prevalence in positive and negative samples
dffilt.pa <- data.frame(pa.pos=taxa_sums(OTUfilt.pa.pos), pa.neg=taxa_sums(OTUfilt.pa.neg),
                        contaminant=contamdffilt.prev$contaminant)
#visualize prevelances in True Samples or Controls
ggplot(data=dffilt.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

## ----prevalence (0.1)------------------------------------------------------------

contamdffilt.prev01 <- isContaminant(OTUfilt, method="prevalence", neg="is.neg", threshold=0.1)
table(contamdffilt.prev01$contaminant)
#FALSE 395 TRUE 7
dffilt01.pa <- data.frame(pa.pos=taxa_sums(OTUfilt.pa.pos), pa.neg=taxa_sums(OTUfilt.pa.neg), contaminant=contamdffilt.prev01$contaminant)
ggplot(data=dffilt01.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.1)") + ylab("Prevalence (True Samples)")

## ----see-prev-.2-----------------------------------------------------------
contamdffilt.prev02 <- isContaminant(OTUfilt, method="prevalence", neg="is.neg", threshold=0.2)
table(contamdffilt.prev02$contaminant)
#FALSE 394 TRUE 8
dffilt02.pa <- data.frame(pa.pos=taxa_sums(OTUfilt.pa.pos), pa.neg=taxa_sums(OTUfilt.pa.neg), contaminant=contamdffilt.prev02$contaminant)
ggplot(data=dffilt02.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.2)") + ylab("Prevalence (True Samples)")

## ----prevalence-.05---------------------------------------------------------
contamdffilt.prev005 <- isContaminant(OTUfilt, method="prevalence", neg="is.neg", threshold=0.05)
table(contamdffilt.prev005$contaminant)
#FALSE 396 TRUE 6
dffilt005.pa <- data.frame(pa.pos=taxa_sums(OTUfilt.pa.pos), pa.neg=taxa_sums(OTUfilt.pa.neg), contaminant=contamdffilt.prev005$contaminant)
ggplot(data=dffilt005.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls threshold 0.05)") + ylab("Prevalence (True Samples)")

#expore decontam items
#make sure you are in the right directory
write.csv(contamdffilt.prev,"contamdffilt.prev01.csv", row.names = TRUE)
write.csv(contamdffilt.prev02,"contamdffilt.prev02.csv", row.names = TRUE)
write.csv(contamdffilt.prev005,"contamdffilt.prev005.csv", row.names = TRUE)
write.csv(dffilt.pa,"dffilt01.pa.csv", row.names = TRUE)
write.csv(dffilt02.pa,"dffilt02.pa.csv", row.names = TRUE)
write.csv(dffilt005.pa,"dffilt005.pa.csv", row.names = TRUE)

#combine above tables to match everything by Feature ID
taxa_dffilt02 <- merge(dffilt02.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt02)[1] <- "Feature_ID"
taxa_contam02 <- merge(contamdffilt.prev02, taxonomy, by= 'row.names')
colnames(taxa_contam02)[1] <- "Feature_ID"
taxa_contam_dffilt02 <- merge(taxa_dffilt02, taxa_contam02, by= 'Feature_ID')
write.csv(taxa_contam_dffilt02,"taxa_contam_dffilt02.csv", row.names = FALSE)

taxa_dffilt01 <- merge(dffilt01.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt01)[1] <- "Feature_ID"
taxa_contam01 <- merge(contamdffilt.prev01, taxonomy, by= 'row.names')
colnames(taxa_contam01)[1] <- "Feature_ID"
taxa_contam_dffilt01 <- merge(taxa_dffilt01, taxa_contam01, by= 'Feature_ID')
write.csv(taxa_contam_dffilt01,"taxa_contam_dffilt01.csv", row.names = FALSE)

taxa_dffilt005 <- merge(dffilt005.pa, taxonomy, by= 'row.names')
colnames(taxa_dffilt005)[1] <- "Feature_ID"
taxa_contam005 <- merge(contamdffilt.prev005, taxonomy, by= 'row.names')
colnames(taxa_contam005)[1] <- "Feature_ID"
taxa_contam_dffilt005 <- merge(taxa_dffilt005, taxa_contam005, by= 'Feature_ID')
write.csv(taxa_contam_dffilt005,"taxa_contam_dffilt005.csv", row.names = FALSE)

#look at files and see what taxa got flagged by decontam
#also look at all other taxa to confirm no obvious contaminants
#manually select which taxa to remove

module load anaconda3
source activate envs/mamba/envs/qiime2-amplicon-2024.2
module unload anaconda3

#Filter out specific taxa identified as contam
#Make txt file with one column labeled "id" with gg2 FeatureIDs to be removed listed below
qiime feature-table filter-features \
--i-table tables/MBRA_feattable_gg2.qza \
--m-metadata-file taxa_to_remove.txt \
--p-exclude-ids True \
--p-filter-empty-samples True \
--o-filtered-table tables/MBRA_feattable_gg2_decontam.qza

#now get rid of the blanks
qiime feature-table filter-samples \
--i-table tables/MBRA_feattable_gg2_decontam.qza \
--m-metadata-file MBRA_blanks.txt \
--p-exclude-ids \
--o-filtered-table tables/MBRA_feattable_gg2_decontam_samples.qza

#peak in to confirm deconm and removing blanks worked
qiime tools export \
--input-path tables/MBRA_feattable_gg2_decontam_samples.qza \
--output-path exported/MBRA_feattable_gg2_decontam_samples

biom convert -i exported/MBRA_feattable_gg2_decontam_samples/feature-table.biom -o exported/MBRA_feattable_gg2_decontam_samples/feature-table-samples.txt --to-tsv

#Add in species level taxonomy
qiime taxa collapse \
--i-table tables/MBRA_feattable_gg2_decontam_samples.qza \
--i-taxonomy tables/MBRA_gg2.tabletaxonomymd5.qza \
--p-level 7 \
--o-collapsed-table tables/MBRA_feattable_species_gg2.qza

qiime tools export \
--input-path tables/MBRA_feattable_species_gg2.qza \
--output-path exported/MBRA_feattable_species

biom convert \
-i exported/MBRA_feattable_species/feature-table.biom \
-o exported/MBRA_feattable_species/feature-table-species.tsv --to-tsv

#Create feature table that only has genus level taxonomy
qiime taxa collapse \
--i-table tables/MBRA_feattable_gg2_decontam_samples.qza \
--i-taxonomy tables/MBRA_gg2.tabletaxonomymd5.qza \
--p-level 6 \
--o-collapsed-table tables/MBRA_feattable_genus_gg2.qza

qiime tools export \
--input-path tables/MBRA_feattable_genus_gg2.qza \
--output-path exported/MBRA_feattable_genus

biom convert \
-i exported/MBRA_feattable_genus/feature-table.biom \
-o exported/MBRA_feattable_genus/feature-table-genus.tsv --to-tsv

#generating relative frequency table for observation

#species level
qiime feature-table relative-frequency \
--i-table tables/MBRA_feattable_species_gg2.qza \
--o-relative-frequency-table tables/MBRA_species_relfreq

qiime tools export \
--input-path tables/MBRA_species_relfreq.qza \
--output-path exported/MBRA_species_relfreq

biom convert \
-i exported/MBRA_species_relfreq/feature-table.biom \
-o exported/MBRA_species_relfreq/feature-table-species-relfreq.tsv --to-tsv

#view barplot on qiime2 view
#export data from there to graph in graphpad
qiime taxa barplot \
--i-table tables/MBRA_feattable_gg2_decontam_samples.qza \
--i-taxonomy tables/MBRA_gg2.tabletaxonomymd5.qza \
--m-metadata-file MBRA_metadata_samples_only.txt \
--o-visualization visualization/MBRA_barplot_combined.qzv

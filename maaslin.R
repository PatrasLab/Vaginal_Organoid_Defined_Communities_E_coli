# Install via Bioconductor (Recommended)
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# Make sure your BiocManager itself is up to date
BiocManager::install("maaslin3")

library(maaslin3)
####################Analyze de novo communities
# -------------------------------------------------------------------------
# Step 1: Load your data
# -------------------------------------------------------------------------
# Input tables can have features/variables as rows or columns, but 
# sample names must match between both files.

# 1. Feature abundance dataframe (e.g., taxonomic relative abundances or counts)
features_file <- "relabund.org.txt"
features_df <- read.table(features_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

# 2. Metadata dataframe (e.g., Diagnosis, Age, SubjectID)
metadata_file <- "metadata.org.txt"
metadata_df <- read.table(metadata_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)


# -------------------------------------------------------------------------
# Step 2: Execute MaAsLin 3
# -------------------------------------------------------------------------
fit_data <- maaslin3(
  input_data     = features_df,   # Your microbiome features
  input_metadata = metadata_df,   # Your clinical/experimental metadata
  output         = "maaslin3_output_org", # Folder where results/plots will save
  
  # Define your model formula (supports lme4 syntax)
  # Example: Diagnosis and Age as fixed effects, SubjectID as a random effect for longitudinal data
  formula        = "~ upec.cfu.4hr", 
  
  # Common Default Parameters
  normalization  = "TSS",         # Total Sum Scaling (recommended for compositionality)
  transform      = "LOG",         # Log transformation (base 2) applied post-normalization
  standardize    = TRUE,          # Z-score standardize continuous metadata (like Age)
  augment        = TRUE,          # Prevents linear separability issues in logistic regression
  
  # For longitudinal/sparse datasets with short timelines, uncomment this if needed:
  # small_random_effects = TRUE,
  
  # Plotting options
  plot_associations = TRUE        # Generates heatmaps and individual core plots automatically
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_output_org_clr", 
  formula        = "~ upec.clear.4hr", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)

########################## Analyze syncoms (all)

features_file <- "relabund.syn.txt"
features_df <- read.table(features_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
metadata_file <- "metadata.syn.txt"
metadata_df <- read.table(metadata_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

fit_data <- maaslin3(
  input_data     = features_df, 
  input_metadata = metadata_df, 
  output         = "maaslin3_syn_all_cfu_4", 
  formula        = "~ upec.cfu.4hr", 
  normalization  = "TSS",         
  transform      = "LOG",       
  standardize    = TRUE,        
  augment        = TRUE,    
  plot_associations = TRUE     
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_clr_4", 
  formula        = "~ upec.clear.4hr", 
  reference = c("no,yes"),
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)
fit_data <- maaslin3(
  input_data     = features_df, 
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_cfu_end", 
  formula        = "~ upec.cfu.end", 
  normalization  = "TSS",        
  transform      = "LOG",       
  standardize    = TRUE,         
  augment        = TRUE,        
  plot_associations = TRUE      
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_clr_end", 
  formula        = "~ upec.clear.end", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)

########################## Analyze syncoms (displacement)

features_file <- "relabund.dis.txt"
features_df <- read.table(features_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
metadata_file <- "metadata.dis.txt"
metadata_df <- read.table(metadata_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

fit_data <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_dis_cfu_4",
  formula        = "~ upec.cfu.4hr", 
  normalization  = "TSS",        
  transform      = "LOG",         
  standardize    = TRUE,          
  augment        = TRUE,   
  plot_associations = TRUE       
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_dis_clr_4", 
  formula        = "~ upec.clear.4hr", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)
fit_data <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_dis_cfu_end", 
  formula        = "~ upec.cfu.end", 
  
  # Common Default Parameters
  normalization  = "TSS",         
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,          
  plot_associations = TRUE       
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_dis_all_clr_end", 
  formula        = "~ upec.clear.end", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)

########################## Analyze syncoms (infection)

features_file <- "relabund.inf.txt"
features_df <- read.table(features_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
metadata_file <- "metadata.inf.txt"
metadata_df <- read.table(metadata_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

fit_data <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_inf_cfu_4",
  formula        = "~ upec.cfu.4hr", 
  normalization  = "TSS",        
  transform      = "LOG",         
  standardize    = TRUE,          
  augment        = TRUE,   
  plot_associations = TRUE       
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_inf_clr_4", 
  formula        = "~ upec.clear.4hr", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)

########################## Analyze syncoms (all) sp collapsed

features_file <- "relabund.syn.col.txt"
features_df <- read.table(features_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
metadata_file <- "metadata.syn.txt"
metadata_df <- read.table(metadata_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

fit_data <- maaslin3(
  input_data     = features_df, 
  input_metadata = metadata_df, 
  output         = "maaslin3_syn_all_col_cfu_4", 
  formula        = "~ upec.cfu.4hr", 
  normalization  = "TSS",         
  transform      = "LOG",       
  standardize    = TRUE,        
  augment        = TRUE,    
  plot_associations = TRUE     
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_col_clr_4", 
  formula        = "~ upec.clear.4hr", 
  reference = c("no,yes"),
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)
fit_data <- maaslin3(
  input_data     = features_df, 
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_col_cfu_end", 
  formula        = "~ upec.cfu.end", 
  normalization  = "TSS",        
  transform      = "LOG",       
  standardize    = TRUE,         
  augment        = TRUE,        
  plot_associations = TRUE      
)
fit_data_clr <- maaslin3(
  input_data     = features_df,  
  input_metadata = metadata_df,   
  output         = "maaslin3_syn_all_col_clr_end", 
  formula        = "~ upec.clear.end", 
  reference = c("no,yes"),
  # Common Default Parameters
  normalization  = "TSS",       
  transform      = "LOG",         
  standardize    = TRUE,         
  augment        = TRUE,         
  plot_associations = TRUE        
)
###### **********************
## GROUP 6 
##
## Saniya Chadha
##
## 2026-12-09
##
##***************************

########## Data prep and set up########## 
rm(list = ls()) #clear the environment please!

library(tidyverse) #load libraries
#install.packages("BiocManager")
#BiocManager::install(c("Biostrings"))
library(Biostrings)
library(ggplot2)

#read the repeat master CSV file, full name is true to include the directory in the output
#if data not set as main directory then change "." to "Data"
csv_files <- list.files("./Data", pattern = "^GCA_.*\\.csv$", full.names = TRUE)
genotype_read_file <- read_csv("./Data/2026-10-19_trich_genotypes.csv")
fasta_files <- list.files("./Data", pattern = "\\.fna$", full.names = TRUE)
length(fasta_files)
length(csv_files)
list.files(".", pattern = "fna")

  
########## Combine RepeatMasker files ########## 
te_raw = csv_files |> 
  set_names(basename) |> #Remove the file path name Data from filename
  map(read_csv) |>  #read the csv files
  list_rbind(names_to = "Assembly_Accession") |> view() #combine the csv files, and create new column with the accession names

########## Combine Genotype file ########## 
genotype_te_combine_file = te_raw |> #main data file with the rows we want to keep
  mutate(Assembly_Accession = str_remove(Assembly_Accession, "\\.csv$")) |> #create a new column with the .csv part removed  
  left_join(genotype_read_file, #finds matches in this file
            by = "Assembly_Accession") #this column links the two tables together 

########## Create clade labels ########## 
te_class_ne = c("T4", "T11", "T10")

te_all_table = genotype_te_combine_file |> 
  mutate(
    te_class = str_remove(matching_class, "/.*"), 
    clade = case_when(
      Genotype %in% te_class_ne ~ "Non-encapsulated", 
      .default = "Encapsulated")) #.defult helps to capture all the other values, similar to if then
summary(te_all_table)
dim(te_all_table)

te_all_table$matching_class |> unique()

########## Remove non-TE ########## 
#keep all the TE classes and remove others using filter 
ls_non_te = c("Simple_repeat", "simple_repeat", "Low_complexity", "Satellite", "snRNA", "rRNA", "ARTEFACT", "Unknown")

te_all = 
  te_all_table |> 
  filter(!te_class %in% ls_non_te) |> 
  select(-matching_class) |> view()

########## Q1a path ########## 
#Filter LTR, count hits in LTR/species
ltr_counts = te_all |> 
  group_by(te_class, Genotype, clade) |> 
  filter(te_class == "LTR") |> 
  summarise(count = n()) |> view()

#
get_genome_size = function(file){
  genome = readDNAStringSet(file) #read the fasta fukes 
  genome_bp = sum(width(genome)) #ength of every sequence and add them
  genotype = basename(file) |> #get the file name 
    str_extract("T[0-9]+") #get the genotype from each file name and store in genotype 
  tibble(
    Genotype = genotype,
    genome_bp = genome_bp)}

genome_sizes = fasta_files |>
  map(get_genome_size) |>
  list_rbind() |>
  mutate(
    genome_mb = genome_bp / 1000000) #Convert bp to Mb
  
ltr_table_mb = ltr_counts |>
  left_join(
    genome_sizes,
    by = "Genotype") |>
  mutate(
    LTR_per_Mb = count / genome_mb) |> view()

#Statistical test
wilcox_q1a = wilcox.test(
  LTR_per_Mb ~ clade,
  data = ltr_table_mb)
wilcox_q1a

#Finally figure time after 4h of work 
Figure_1 = ggplot(
  ltr_table_mb,
  aes(
    x = clade,
    y = LTR_per_Mb,
    colour = clade)) +
  geom_boxplot() +
  labs(
    title = "LTR abundance by clade",
    x = "Clade",
    y = "LTR hits per Mb")
Figure_1

ggsave(
  "Output/Figure1_LTR_per_Mb.png",
  plot = Figure_1)
  
########## Q1b path ########## 
# Keep only LTR rows
ltr_sequences = te_all |>
  filter(te_class == "LTR")

# Convert sequences to DNAStringSet
dna_seq = DNAStringSet(ltr_sequences$nucl_seq)

# Calculate 4-mer frequencies
df_4mer_freq = oligonucleotideFrequency(
  x = dna_seq,
  width = 4,
  as.prob = TRUE)

# Convert to dataframe
df_4mer_freq = as.data.frame(df_4mer_freq)

# Add data back
df_4mer_freq$Genotype = ltr_sequences$Genotype
df_4mer_freq$clade = ltr_sequences$clade

# Pool all LTRs within each species
kmer_profiles = df_4mer_freq |>
  group_by(Genotype, clade) |>
  summarise(
    across(where(is.numeric), mean),
    .groups = "drop")

########## PCA ##########
# Remove columns
kmer_matrix = kmer_profiles |>
  select(-Genotype, -clade)

# Run PCA
pca_results = prcomp(
  kmer_matrix,
  scale. = TRUE)

# Extract PCA coordinates
pca_scores = as.data.frame(pca_results$x)

# Add species information back
pca_scores$Genotype = kmer_profiles$Genotype
pca_scores$clade = kmer_profiles$clade

dim(pca_scores)
head(pca_scores)
nrow(kmer_profiles)
summary(kmer_profiles)

nrow(pca_scores)
head(pca_scores)
names(pca_scores)

# Figure 2
Figure_2 = ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    colour = clade,
    label = Genotype)) +
  geom_point() +
  geom_text() +
  theme_bw() +
  labs(
    title = "PCA of LTR 4-mer frequencies",
    x = "PC1",
    y = "PC2")
Figure_2

#save the plot
ggsave(
  "Output/Figure2_PCA.png",
  plot = Figure_2
)

########## Hierarchical clustering ##########
distance_matrix = dist(kmer_matrix)
hc = hclust(distance_matrix)

plot(
  hc,
  labels = kmer_profiles$Genotype,
  main = "LTR k-mer clustering",
  xlab = "",
  sub = "")
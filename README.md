# Trichinella-Transposable-Element-Analysis

Comparative analysis of transposable element dynamics across Trichinella clades using RepeatMasker annotations, LTR abundance analysis, 4-mer sequence profiling, PCA, and hierarchical clustering.

# Comparative Transposable Element Dynamics Across *Trichinella* Clades

**Course:** BINF\*6210 – Bioinformatics\
**Assignment:** Assignment 3\
**Group:** Group 6\
**Author:** Saniya Chadha\
**Date:** December 9, 2026

## Project Overview

This project investigates transposable element (TE) dynamics across different *Trichinella* genotypes, with a focus on Long Terminal Repeat (LTR) retrotransposons.

Using RepeatMasker annotation files and genome sequence data, we compared LTR abundance and sequence composition between encapsulated and non-encapsulated *Trichinella* clades.

The project combines repeat annotation processing, genome size normalization, statistical analysis, k-mer frequency profiling, principal component analysis (PCA), and hierarchical clustering to explore patterns of transposable element variation across genotypes.

## Research Objectives

The analysis focuses on three main objectives:

1.  **LTR abundance:** Compare the abundance of LTR elements between encapsulated and non-encapsulated clades, normalized by genome size (LTR hits per Mb).
2.  **LTR sequence composition:** Calculate 4-mer nucleotide frequencies across LTR sequences and use PCA to investigate differences in sequence composition between genotypes.
3.  **Sequence similarity:** Apply hierarchical clustering to examine similarities in LTR 4-mer profiles across genotypes.

## Dataset

The analysis uses:

- RepeatMasker annotation CSV files from 11 *Trichinella* genome assemblies.
- Genome FASTA (`.fna`) files used to calculate genome sizes.
- A genotype metadata file linking genome assembly accessions to their corresponding genotypes and clade classifications.

Genotypes T4, T10, and T11 were classified as non-encapsulated. The remaining genotypes were classified as encapsulated.

Non-transposable element annotations, including simple repeats, low-complexity regions, satellites, rRNA, snRNA, artefacts, and unknown annotations, were excluded from the analysis.

## Methods and Analysis

### 1. Data Preparation

- Imported RepeatMasker annotation files using `readr` and `purrr`.
- Combined the 11 annotation files into a single dataset.
- Joined genotype metadata using genome assembly accession numbers.
- Classified genotypes into encapsulated and non-encapsulated clades.
- Filtered out non-TE annotations.

### 2. LTR Abundance Analysis

- Filtered the dataset to retain LTR annotations.
- Counted LTR hits for each genotype.
- Calculated genome sizes from FASTA files using `Biostrings`.
- Normalized LTR counts by genome size (Mb).
- Used a Wilcoxon rank-sum test to compare LTR abundance between clades.
- Visualized the results using a boxplot.

### 3. LTR 4-mer Frequency Analysis

- Extracted LTR nucleotide sequences.
- Calculated normalized 4-mer nucleotide frequencies using `oligonucleotideFrequency()` from `Biostrings`.
- Averaged 4-mer frequencies across LTR sequences within each genotype.
- Generated genotype-level 4-mer profiles.

### 4. Principal Component Analysis (PCA)

- Applied PCA to the genotype-level 4-mer frequency profiles.
- Standardized variables before PCA using `scale. = TRUE`.
- Visualized genotype-level sequence composition patterns using the first two principal components.

### 5. Hierarchical Clustering

- Calculated Euclidean distances between genotype-level 4-mer profiles.
- Performed hierarchical clustering using the average linkage method.
- Visualized similarities between genotypes using a dendrogram.

## Tools and Packages

The project was implemented in R using:

| Package      | Purpose                                                  |
|--------------|----------------------------------------------------------|
| `tidyverse`  | Data manipulation, processing, and visualization         |
| `Biostrings` | DNA sequence processing and k-mer frequency calculations |
| `ggplot2`    | Data visualization                                       |
| `purrr`      | Iterative processing of multiple files                   |

Additional functions used include `prcomp()`, `dist()`, `hclust()`, and `wilcox.test()`.

## Repository Structure

``` text
Trichinella-TE-Analysis/
│
├── Data/
│   ├── RepeatMasker annotation CSV files
│   ├── Genome FASTA files (.fna)
│   └── Genotype metadata CSV
│
├── Output/
│   ├── Figure1_LTR_per_Mb.png
│   └── Figure2_PCA.png
│
├── Assignment_3.R
│
└── README.md
```

*Note: The repository structure is illustrative. Update the filenames to match the files included in your repository.*

## How to Run

1.  Install R and RStudio.
2.  Install the required packages:

``` r
install.packages("tidyverse")
install.packages("ggplot2")
install.packages("BiocManager")
BiocManager::install("Biostrings")
```

3.  Organize the input files into the appropriate directories.
4.  Update the file paths in the R script if necessary.
5.  Create the `Output/` directory if it does not already exist.
6.  Run the R script.

## Outputs

The analysis generates:

- **Figure 1:** Boxplot comparing LTR hits per Mb between encapsulated and non-encapsulated clades.
- **Figure 2:** PCA plot showing genotype-level clustering based on LTR 4-mer nucleotide frequencies.
- **Hierarchical clustering dendrogram:** Visualizing similarities in LTR sequence composition across genotypes.

## Learning Outcomes

This project provided experience with:

- Processing and integrating multi-file genomic datasets.
- Working with genome assembly and repeat annotation data.
- Using R and Bioconductor for sequence analysis.
- Applying genome size normalization and non-parametric statistical testing.
- Exploring nucleotide sequence composition using k-mer frequencies.
- Applying multivariate analysis and hierarchical clustering to genomic data.

------------------------------------------------------------------------

**Academic Project:** Completed as part of BINF\*6210 – Bioinformatics, Group 6.

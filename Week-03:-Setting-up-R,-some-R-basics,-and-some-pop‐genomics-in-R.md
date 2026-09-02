# Week 3 Tutorial: R & RStudio Setup, Basic R Operations, & Population Genomics Analysis

**Course:** Biol 693A SPTP: Evolutionary Genomic Analysis  

---

## 1. Setting Up R & RStudio

In this tutorial, you will set up R and RStudio to perform basic data manipulation, visualization, and population genomic analyses. Follow the instructions below depending on your operating system.

### Windows Setup

1. **Install R:** Download and install the latest version of R from the [CRAN Windows Repository](https://cran.r-project.org/bin/windows/base/).
2. **Install RStudio:** Download and install RStudio Desktop (Open Source License) from the [Posit Website](https://posit.co/download/rstudio-desktop/).
3. **Install Rtools (Required for Compiling Packages):**
   * Download the Rtools installer matching your R version from [CRAN Rtools](https://cran.r-project.org/bin/windows/Rtools/).
   * Run the `.exe` installer using default settings.
   * *Why Rtools?* Rtools provides building equipment (C/C++ compilers, `make`) necessary to compile R packages directly from source code repositories like GitHub or Bioconductor.

### macOS Setup

1. **Install R:** Download and install R from the [CRAN macOS Repository](https://cran.r-project.org/bin/macosx/). Ensure you select the appropriate installer for your Mac architecture:
   * **Apple Silicon (M1/M2/M3/M4):** Select the `R-x.x.x-arm64.pkg` binary.
   * **Intel Macs:** Select the `R-x.x.x-x86_64.pkg` binary.
2. **Install RStudio:** Download and install RStudio Desktop from the [Posit Website](https://posit.co/download/rstudio-desktop/).
3. **Install Xcode Command Line Tools (macOS Equivalent to Rtools):**
   * Open **Terminal** (`Cmd + Space` -> type `Terminal`) and execute:
     ```bash
     xcode-select --install
     ```
   * *Why Xcode Tools?* macOS uses Xcode Command Line Tools to compile native C/C++ code required by heavy computational libraries in genomic packages.

---

## 2. Basic R Skills & Environment Verification

### Setting Up Your Working Directory

Your working directory is the main folder where R reads input files (like VCFs or CSVs) and writes output plots/data.

#### Method A: Setting Working Directory via RStudio Graphical Interface

#### First, move to your home folder ~, or the squiggly tilde thing is a shortcut to HOME

```{r}

setwd("~")
getwd()

# create a new directory called evo-genomics-notebook in your home directory/folder

dir.create("evo-genomics-notebook")
setwd("~/evo-genomics-notebook")
getwd()

```

1. Go to the top menu bar in RStudio: **Session** $\rightarrow$ **Set Working Directory** $\rightarrow$ **Choose Directory...**

2. Select your course folder (e.g., `~/evo-genomics-notebook`).

### 

#### Method B: Setting Working Directory via Code
Run the following code in your R console or script:

```R
# Check your current directory location
getwd()

# Set working directory to your project folder (Replace path with your own path)
# Windows path format:
setwd("C:/Users/username/evo-genomics-notebook")

# macOS path format:
setwd("~/evo-genomics-notebook")

# Verify directory change
getwd()

```

## 3. Basic R Commands, Package Management, & Object Assignment


```{r}
# ==============================================================================
# BASIC R SYNTAX AND PACKAGE INSTALLATION
# ==============================================================================

# 1. Object Assignment using '<-'
# In R, we use '<-' to store values into named objects.
x <- 10
y <- 5
gene_length <- x * y
print(gene_length)

# Basic built-in mathematical functions
sample_depths <- c(12, 15, 8, 22, 19, 30)
mean(sample_depths)
sd(sample_depths)
length(sample_depths)

```

### 2. Package Installation Methods

```{r}

# ------------------------------------------------------------------------------
# 2. Package Installation Methods
# ------------------------------------------------------------------------------

# Option A: Standard CRAN Installation
install.packages("tidyverse")  # Data manipulation & ggplot2 tools
install.packages("vcfR")       # Parsing & manipulating VCF files
install.packages("adegenet")   # Population genetics structures

# Option B: Bioconductor Installation (for genomic/bioinformatic packages)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("LEA")    # Landscape & Ecological Association Software

# Option C: GitHub Installation (using remotes/devtools)
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

# remotes::install_github("developer/repository_name")

```

### 3. Loading Package Libraries

```{r}

# ------------------------------------------------------------------------------
# 3. Loading Package Libraries
# ------------------------------------------------------------------------------
# Package loading unlocks custom tools and functions in your active session.
library(tidyverse)
library(vcfR)
library(adegenet)

```


## 4. Data Visualization Practice with ggplot2

### ggplot2 structures plots layer-by-layer using aesthetics (aes()) and geometries (geom_*). 
### We will practice using the built-in iris dataset.

```{r}

# ==============================================================================
# DATAVIZ PRACTICE WITH GGPLOT2 AND IRIS DATASET
# ==============================================================================

library(ggplot2)  # if not already loaded

# load the data (which is provided with R)
data(iris)
# Inspect the iris dataset structure
head(iris)

# ------------------------------------------------------------------------------
# Scatter Plot: Sepal Length vs. Sepal Width by Species
# ------------------------------------------------------------------------------
p_iris <- ggplot(iris, aes(x = Sepal.Length, y = Sepal.Width, color = Species, shape = Species)) +
  geom_point(size = 3, alpha = 0.8) +
  theme_bw(base_size = 11) +
  labs(
    title = "Sepal Dimensions across Iris Species",
    x = "Sepal Length (cm)",
    y = "Sepal Width (cm)"
  ) +
  theme(panel.grid.minor = element_blank())

# Render plot in viewer
print(p_iris)

# Save plot to working directory
ggsave("iris_sepal_scatter.pdf", p_iris, width = 6, height = 4.5)

#### You can also manually save as pdf, jpg, etc. In the 'plots' window of Rstudio (bottom right) click 'export' and select pdf. Set the desired dimensions, then click 'preview.' You can then save the figure as a pdf in Adobe Acrobat.

```

## 5. Basic Population Genetics & Population Structure Analysis

### Background:

-**Observed Heterozygosity (Ho)**: The proportion of individuals in a sample that are heterozygous at a given locus.

-**Expected Heterozygosity (He or Hs)**: The proportion of heterozygosity expected under Hardy-Weinberg Equilibrium given population allele frequencies.

-**Inbreeding Coefficient (Fis)**: Measures the extent of individual inbreeding relative to the subpopulation, defined as Fis = (He - Ho)/He. 

-Positive values indicate a deficiency of heterozygotes (inbreeding or population structure/Wahlund effect), while negative values indicate excess heterozygosity.

-**Principal Component Analysis (PCA)**: A non-parametric dimensionality reduction technique that summarizes high-dimensional SNP allele dosage data into orthogonal axes (PCs) capturing maximal genetic variance without requiring dynamic population model assumptions (Patterson et al., 2006).


## running Ho, He, Fis, and PCA in R

## POPULATION GENETICS PIPELINE: SCUTELLARIA SAXATILIS DATASET


## Scutellaria saxatilis is a rare member of the mint family with a patchy distribution throughout the eastern USA. We sample populations in OH, VA, and WV


<img width="390" height="320" alt="Scut_sax" src="https://github.com/user-attachments/assets/ef4e6b0a-5352-449e-8413-99a9e6eb288f" />

wildflowersearch.org


```{r}
# ------------------------------------------------------------------------------
# Step 0: Check and Install Missing Packages Automatically
# ------------------------------------------------------------------------------
required_packages <- c("vcfR", "adegenet", "hierfstat", "tidyverse", "ggsci")

new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages) > 0) {
  install.packages(new_packages, repos = "[https://cloud.r-project.org/](https://cloud.r-project.org/)")
}

```

```{r}
# ------------------------------------------------------------------------------
# Step 0b: Load Required Libraries
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(vcfR)
  library(adegenet)
  library(hierfstat)
  library(tidyverse)
  library(ggsci)
})

```

```{r}
# ------------------------------------------------------------------------------
# Step 1: Data Loading & Metadata Alignment
# ------------------------------------------------------------------------------
# Load Metadata
meta <- read.csv("master_metadata_scut_2026_07_27.csv", stringsAsFactors = FALSE)

# Read VCF file
vcf <- read.vcfR("Tassel_filtered_2023_12_06_noindels.vcf", verbose = FALSE)

# Convert VCF object to genind structure
genind_obj <- vcfR2genind(vcf)

# Align metadata sample order with VCF genind order
sample_names <- indNames(genind_obj)
meta <- meta[match(sample_names, meta$name_in_vcf), ]

# Assign population strata
strata(genind_obj) <- data.frame(
  State = meta$state,
  Pop = meta$pop,
  Subpop = meta$subpop
)
pop(genind_obj) <- meta$state

```


```{r}
# ------------------------------------------------------------------------------
# Step 2: Genetic Diversity Metrics (Ho, He, Fis)
# ------------------------------------------------------------------------------
# Convert genind to hierfstat structure
hf_obj <- genind2hierfstat(genind_obj, pop = meta$state)

# Compute basic statistics (Ho, Hs/He, Fis per locus and population)
pop_stats <- basic.stats(hf_obj)

# Summarize per-population metrics
diversity_summary <- data.frame(
  State = names(colMeans(pop_stats$Ho, na.rm = TRUE)),
  Ho    = colMeans(pop_stats$Ho, na.rm = TRUE),
  He    = colMeans(pop_stats$Hs, na.rm = TRUE),
  Fis   = colMeans(pop_stats$Fis, na.rm = TRUE)
)

print(diversity_summary)

```


```{r}

# ------------------------------------------------------------------------------
# Step 3: Principal Component Analysis (PCA) & Outlier Filtering
# ------------------------------------------------------------------------------
# Impute missing locus values with mean allele frequency for initial PCA pass
gen_imputed <- tab(genind_obj, NA.method = "mean")

# Pass 1: Perform initial PCA to identify extreme outliers
pca_pass1 <- dudi.pca(gen_imputed, scannf = FALSE, nf = 2)

# Identify outliers based on PC2 coordinates (PC2 > 25 or PC2 < -10)
outliers <- rownames(pca_pass1$li)[pca_pass1$li$Axis2 > 25 | pca_pass1$li$Axis2 < -10]

# Repeat filtering loop to catch secondary outliers driven by updated axes
genind_clean <- genind_obj[!indNames(genind_obj) %in% outliers, ]
gen_imputed_pass2 <- tab(genind_clean, NA.method = "mean")
pca_pass2 <- dudi.pca(gen_imputed_pass2, scannf = FALSE, nf = 2)

# Identify any additional outlier after re-scaling
outliers_pass2 <- rownames(pca_pass2$li)[pca_pass2$li$Axis2 > 25]
all_outliers <- unique(c(outliers, outliers_pass2))

# Filter genind and metadata objects for final clean run
genind_clean <- genind_obj[!indNames(genind_obj) %in% all_outliers, ]
meta_clean   <- meta[!meta$name_in_vcf %in% all_outliers, ]

# Final PCA on cleaned dataset
gen_imputed_final <- tab(genind_clean, NA.method = "mean")
pca_res <- dudi.pca(gen_imputed_final, scannf = FALSE, nf = 4)

# Calculate variance explained
percent_var <- (pca_res$eig / sum(pca_res$eig)) * 100

# Store clean PC coordinates
meta_clean$PC1 <- pca_res$li$Axis1
meta_clean$PC2 <- pca_res$li$Axis2

# Print removed sample names to console for record-keeping
cat("Removed Outlier Samples:", paste(all_outliers, collapse = ", "), "\n")

```


```{r}

# ------------------------------------------------------------------------------
# Step 4: Plot & Export Cleaned PCA Results
# ------------------------------------------------------------------------------
p_pca <- ggplot(meta_clean, aes(x = PC1, y = PC2, fill = subpop, shape = state)) +
  geom_point(size = 3.5, stroke = 0.3, color = "black") +
  scale_shape_manual(values = c("OH" = 21, "VA" = 22, "WV" = 24)) +
  scale_fill_igv() +
  labs(
    title = "Principal Component Analysis (PCA - Outliers Removed)",
    x = paste0("PC1 (", round(percent_var[1], 1), "% Var)"),
    y = paste0("PC2 (", round(percent_var[2], 1), "% Var)"),
    fill = "Subpopulation",
    shape = "State"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 3.5, color = "black"))
  )

print(p_pca)

# Save figure output
ggsave("Figure1_PCA_Ordination_Cleaned.pdf", p_pca, width = 8, height = 6)

```

# How to save your entire R session

## You can save your data, loaded libraries, plots, etc. and reload them later:

```{r}


save.image(file = "my_workspace.RData")
# Or whatever you would like to call your session, for example "Scutellaria_popgen_2026_09_01.RData"

# To reload in a later session:
load("my_workspace.RData")

```

## 6. A few follow-up questions.

## Q1. How would you characterize these populations at the state/regional level, in terms of Ho, He, and Fis?

## Q2. Can you come up with some R code, on your own (use any resources at your disposal), to calculate the ratio of Ho/He? Can you then use an R command to add those values as an extra column in the table below? 

```{r}

print(diversity_summary)
#    State         Ho         He       Fis
# OH    OH 0.03450745 0.07198302 0.4687619
# VA    VA 0.03671553 0.08497867 0.4264113
# WV    WV 0.05583188 0.06413520 0.1307114

```

## Q3. Examine the PCA output. How would you describe the population structure of S. saxatilis, if there is any? Are there any patterns of distinctness among states or localities (subpopulations)?




#### Citations

```{r}
Patterson, N., Price, A. L., & Reich, D. (2006). Population structure and eigenanalysis. PLoS Genetics, 2(12), e190.

Knaus, B. J., & Grünwald, N. J. (2017). vcfr: a package to manipulate and visualize VCF data in R. Molecular Ecology Resources, 17(1), 44-53.

Jombart, T. (2008). adegenet: a R package for the multivariate analysis of genetic markers. Bioinformatics, 24(11), 1403-1405.

Goudet, J. (2005). hierfstat, a package for r to compute and test hierarchical F-statistics. Molecular Ecology Notes, 5(1), 184-186.

```

# PART I. Read mapping and variant (SNP calling) (UNIX/BASH)

# Preliminary: Download all data (paired-end fastq files) and the metadata file from the link in eCampus


# 0. Activate conda and install software and dependencies

```bash
conda activate bio-tools
conda install -c bioconda -c conda-forge bwa-mem2 samtools bcftools seqtk bedtools
```

# If bio-tools is not already a conda environment you installed:

```bash

conda info --envs   # list all conda environments

conda create -n bio-tools -c bioconda -c conda-forge \
    bwa-mem2 \
    samtools \
    bcftools \
    seqtk \
    bedtools -y

```

# 1. Determine available CPU threads (n - 1) for parallel/multithreading. This will seriously speed things up!

```bash

THREADS=$(( $(nproc) - 1 ))
echo "Using ${THREADS} threads for processing."

```

# If you have not already:

```bash

mkdir 693A_data #make new working directory and cd to it
cd 693A_data

```

# Inspect the top of the reference genome

```bash

head Scut_reference.fasta

```

# Trim trailing/leading repeat motifs and clean sequence headers. 

## Use seqtk to trim low-complexity/adapter ends (e.g., 20bp terminal trim)

```bash

seqtk trimfq -b 20 -e 20 Scut_reference.fasta > Scut_reference_trimmed.fasta

# Verify header consistency
grep "^>" Scut_reference_trimmed.fasta | head -n 5

```


# 2. Index reference genome

```bash

bwa-mem2 index Scut_reference_trimmed.fasta
samtools faidx Scut_reference_trimmed.fasta

```

# 3. Verify/Set THREADS variable

```bash

THREADS="${THREADS:-$(($(nproc) - 1))}"
if [ "$THREADS" -lt 1 ]; then THREADS=1; fi
echo "Running alignment with ${THREADS} threads."


# 4. Convert Windows CR-LF line endings in metadata if present

```bash

sed -i 's/\r$//' samples2.txt

```

# 5. Create output directory

```bash

mkdir -p bams

```

# 6. Use a bash "while" loop for mapping the reads to the reference with bwa-mem2 

# THIS MAY TAKE A LITTLE WHILE, SO SIT TIGHT!

```bash

tail -n +2 samples2.txt | while read -r SAMPLE POP; do
    # Skip empty lines
    [ -z "$SAMPLE" ] && continue

    echo "=================================================="
    echo "Processing Sample: ${SAMPLE} (Population: ${POP})"
    echo "=================================================="

    R1="reads/${SAMPLE}_R1.fastq.gz"
    R2="reads/${SAMPLE}_R2.fastq.gz"
    OUT_BAM="bams/${SAMPLE}.sorted.bam"

    RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${POP}"

    #  alignment and sorting stream
    bwa-mem2 mem -t "${THREADS}" -R "${RG}" Scut_reference_trimmed.fasta "${R1}" "${R2}" | \
        samtools view -@ "${THREADS}" -u - | \
        samtools sort -@ "${THREADS}" -o "${OUT_BAM}" -

    # Index sorted BAM
    samtools index -@ "${THREADS}" "${OUT_BAM}"

    # Calculate summary statistics
    samtools flagstat "${OUT_BAM}" > "bams/${SAMPLE}.flagstat.txt"

    echo "Done: ${OUT_BAM}"
done

```

***

### Reality check 1: What did the command above just do?


# 7. Call SNPs with bcftools

```bash

mkdir -p vcf

```

# 7A. Create a list of all sorted BAM files

```bash

ls bams/*.sorted.bam > bams/bam_list.txt

```

# 7B. Run mpileup and variant calling

```bash

bcftools mpileup \
    --threads ${THREADS} \
    -f Scut_reference_trimmed.fasta \
    -b bams/bam_list.txt \
    -a FORMAT/AD,FORMAT/DP \
    -d 8000 | \
bcftools call \
    --threads ${THREADS} \
    -m \
    -v \
    -O z \
    -o vcf/populations_raw.vcf.gz

```

### Reality check 2: what did the command above just do? What do all the flags mean (-m, -d, etc.)? 

```bash

# use the 'man' command to view the manual for any software
man bcftools

# or, use the --help or -h flag
bcftools -h
bcftools --help

```



# Index the VCF file

```bash

tabix -p vcf vcf/populations_raw.vcf.gz

# Clean up corrupted file from the previous failed attempt (This is just and internal note for Craig because he messed something up before. Nevermind this).
# rm -f vcf/populations_filtered_snps.vcf.gz*

```

# 8. Filter for biallelic SNPs using explicit INFO/DP and QUAL thresholds
### DP = coverage depth, which we set to a minimum of 10x here
### basically, we want to remove insertion/deletion variants and any sites with >2 alleles

```bash

bcftools view \
    -v snps \
    -m2 -M2 \
    -i 'QUAL >= 30 && INFO/DP >= 10' \
    vcf/populations_raw.vcf.gz \
    -O z -o vcf/populations_filtered_snps.vcf.gz

```

# 9. Index the filtered VCF

```bash

tabix -p vcf vcf/populations_filtered_snps.vcf.gz

```

# 10. Generate and inspect summary stats

```bash

bcftools stats vcf/populations_filtered_snps.vcf.gz > vcf/vcf_stats.txt
cat vcf/vcf_stats.txt | grep "^SN"

```

# 11. If you want to, inspect the vcf file, which is a one-stop shop for all SNP information
### It probably looks like a bunch of gobbly goop to you

```bash

# View the VCF header lines (definitions and sample names)
bcftools view -h vcf/populations_filtered_snps.vcf.gz | tail -n 5

# View the first few SNP records (CHROM, POS, REF, ALT, QUAL, FORMAT, and Genotypes)
bcftools view -H vcf/populations_filtered_snps.vcf.gz | head -n 5

```



# ==============================================================================
# PART II. Evolutionary Genomics Downstream Analysis in R
# ==============================================================================

# 0. Install required packages if not already present

```{r}

required_packages <- c("vcfR", "adegenet", "hierfstat", "ggplot2", 
                       "pheatmap", "reshape2", "gridExtra", "dplyr")

new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)


# Load required packages
library(vcfR)
library(adegenet)
library(hierfstat)
library(ggplot2)
library(pheatmap)
library(reshape2)
library(gridExtra)

```

# 1. Setup Working Directory and Load Data (or use the Rstudio menu)

```{r}

# Navigate to whatever your working directory is
setwd("C:/Users/cfb0001/693A_data")

```

```{r}

meta <- read.table("samples2.txt", header = TRUE, stringsAsFactors = FALSE)
colnames(meta) <- c("sample", "pop")

vcf <- read.vcfR("vcf/populations_filtered_snps.vcf.gz")
gen <- vcfR2genlight(vcf)

# Align sample order and assign population factors
meta <- meta[match(indNames(gen), meta$sample), ]
pop(gen) <- as.factor(meta$pop)

# have a look at the genind object:
gen

```

# 1: Principal Component Analysis

```{r}

gen_matrix <- tab(gen, NA.method = "mean")
pca_res <- prcomp(gen_matrix, center = TRUE, scale. = FALSE)

pca_df <- as.data.frame(pca_res$x)
pca_df$sample <- indNames(gen)
pca_df$pop <- pop(gen)

eigs <- pca_res$sdev^2
pc1_var <- round((eigs[1] / sum(eigs)) * 100, 2)
pc2_var <- round((eigs[2] / sum(eigs)) * 100, 2)

```

## Plot the PCA

```{r}

ggplot(pca_df, aes(x = PC1, y = PC2, color = pop, label = sample)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(geom = "polygon", aes(fill = pop), alpha = 0.15, show.legend = FALSE) +
  scale_color_manual(values = c("OH-LV" = "#E69F00", "VA-BHG" = "#56B4E9", "WV-SR" = "#009E73")) +
  scale_fill_manual(values = c("OH-LV" = "#E69F00", "VA-BHG" = "#56B4E9", "WV-SR" = "#009E73")) +
  labs(
    title = "Principal Component Analysis (PCA)",
    x = paste0("PC1 (", pc1_var, "% variance)"),
    y = paste0("PC2 (", pc2_var, "% variance)"),
    color = "Population"
  ) +
  theme_minimal(base_size = 14)

```

# Part 2: Pairwise Fst Matrix & Heatmap

```{r}

# Define genotypes
gen_mat <- as.matrix(gen)
hf_mat <- gen_mat
hf_mat[gen_mat == 0] <- 11
hf_mat[gen_mat == 1] <- 12
hf_mat[gen_mat == 2] <- 22

# Create a data frame for analysis

hf_data <- data.frame(pop = pop(gen), hf_mat)

overall_stats <- wc(hf_data)
cat("Overall Weir & Cockerham Fst:", round(overall_stats$FST, 4), "\n")

```

## run pairwise Fst analysis and plot

```{r}

pairwise_fst <- pairwise.WCfst(hf_data)

pheatmap(
  pairwise_fst,
  display_numbers = TRUE,
  number_format = "%.3f",
  fontsize_number = 12,
  main = "Pairwise Weir & Cockerham Fst Heatmap",
  color = colorRampPalette(c("#F7FCF5", "#74C476", "#00441B"))(50),
  cluster_rows = FALSE,
  cluster_cols = FALSE
)

```

# Part 3: Evolutionary Forces

```{r}

het_stats <- basic.stats(hf_data)

# 3.1 Drift: SFS & Heterozygosity
allele_counts <- colSums(as.matrix(gen), na.rm = TRUE)
allele_counts <- allele_counts[!is.na(allele_counts)]
sfs_df <- data.frame(Allele_Count = factor(allele_counts))

p_sfs <- ggplot(sfs_df, aes(x = Allele_Count)) +
  geom_bar(fill = "#0072B2", color = "black", width = 0.7) +
  labs(title = "Site Frequency Spectrum (SFS)", x = "Alternate Allele Count", y = "Number of Loci") +
  theme_classic(base_size = 12)

ho_means <- colMeans(het_stats$Ho, na.rm = TRUE)
hs_means <- colMeans(het_stats$Hs, na.rm = TRUE)
pop_names <- levels(pop(gen))

pop_het <- data.frame(
  pop = factor(rep(pop_names, 2), levels = pop_names),
  Metric = factor(c(rep("Expected (Hs)", length(pop_names)), rep("Observed (Ho)", length(pop_names))),
                  levels = c("Expected (Hs)", "Observed (Ho)")),
  Value = c(hs_means[pop_names], ho_means[pop_names])
)
pop_het$Value[is.na(pop_het$Value)] <- 0

p_het <- ggplot(pop_het, aes(x = pop, y = Value, fill = Metric)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", width = 0.7) +
  scale_fill_manual(values = c("Expected (Hs)" = "#0072B2", "Observed (Ho)" = "#D55E00")) +
  labs(title = "Drift Signature: Ho vs. Hs", x = "Population", y = "Mean Heterozygosity") +
  theme_minimal(base_size = 12)

grid.arrange(p_sfs, p_het, ncol = 2)

```


# 3.2 Selection: Fst Outlier Scan

```{r}


if ("Fst" %in% colnames(het_stats$perloc)) {
  locus_fst <- het_stats$perloc$Fst
} else {
  locus_fst <- het_stats$perloc$FST
}
locus_fst[is.na(locus_fst) | locus_fst < 0] <- 0

outlier_df <- data.frame(Locus = 1:length(locus_fst), FST = locus_fst)
fst_threshold <- quantile(outlier_df$FST, 0.95, na.rm = TRUE)

ggplot(outlier_df, aes(x = Locus, y = FST)) +
  geom_point(aes(color = FST >= fst_threshold), size = 2.5) +
  geom_hline(yintercept = fst_threshold, linetype = "dashed", color = "red") +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "#D55E00")) +
  labs(title = "Locus-Specific Fst Outlier Scan (Selection)", x = "SNP Index", y = "Fst") +
  theme_minimal(base_size = 14)

```

# 3.3 Migration: Isolation by Distance: are genetic and geographic distance correlated?

```{r}

# Add lat/lon data 
pop_coords <- data.frame(pop = c("OH-LV", "VA-BHG", "WV-SR"), lat = c(41.1, 37.2, 38.8), lon = c(-81.5, -80.4, -79.8))
geo_dist <- as.matrix(dist(pop_coords[, c("lon", "lat")]))
rownames(geo_dist) <- colnames(geo_dist) <- pop_coords$pop
lin_fst <- pairwise_fst / (1 - pairwise_fst)

common_pops <- intersect(rownames(pairwise_fst), pop_coords$pop)
ibd_df <- data.frame(Geo_Dist = geo_dist[common_pops, common_pops][lower.tri(geo_dist[common_pops, common_pops])],
                     Lin_Fst  = lin_fst[common_pops, common_pops][lower.tri(lin_fst[common_pops, common_pops])])

ggplot(ibd_df, aes(x = Geo_Dist, y = Lin_Fst)) +
  geom_point(size = 4, color = "#7570B3") +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  labs(title = "Isolation by Distance", x = "Geographic Distance", y = "Linearized Fst") +
  theme_classic(base_size = 14)

```

# 3.4 Non-Random Mating: Fis -- inbreeding coefficients

```{r}

Ho_mat <- het_stats$Ho
Hs_mat <- het_stats$Hs
Fis_mat <- 1 - (Ho_mat / Hs_mat)

fis_list <- list()
for (p in pop_names) {
  p_fis <- Fis_mat[, p]
  p_fis <- p_fis[is.finite(p_fis)]
  if (length(p_fis) == 0) p_fis <- 0
  fis_list[[p]] <- data.frame(Population = p, FIS = p_fis)
}
fis_df <- do.call(rbind, fis_list)

ggplot(fis_df, aes(x = Population, y = FIS, fill = Population)) +
  geom_boxplot(alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c("OH-LV" = "#E69F00", "VA-BHG" = "#56B4E9", "WV-SR" = "#009E73")) +
  labs(title = "Non-Random Mating: Fis Distribution", x = "Population", y = "Fis") +
  theme_minimal(base_size = 14)

```

# 4. Interpretation of the results: Answer the following questions


### A. What is a bam file, and what is a vcf file (what information do they contain)? Can you view a bam file from the command line? What about a vcf file?

### B. Compare your PCA clustering with the pairwise Fst heatmap. Which population pairs show the highest degree of genetic differentiation? Does PC1 separate populations geographically or by specific regional lineages?

### C. In the Fst outlier scan, what does a SNP with an exceptionally high Fst value (e.g., $F_{ST} > 0.6$) suggest about that specific locus compared to genome-wide average Fst? How would you rule out genetic drift as the primary cause of high Fst at that single locus?

### D. Which population shows evidence of non-random mating or selection favoring heterozygous genotypes? Why do VA-BHG and WV-SR show no variance in Fis across loci?

# Part 5: Independent Challenge

## Challenge Task: Individual Admixture & K-Means Structure Discovery

### Standard Fst analyses rely on pre-defined population labels (OH-LV, VA-BHG, WV-SR). Your task is to perform an unsupervised, model-free individual clustering analysis using Discriminant Analysis of Principal Components (DAPC) or K-means clustering to determine the optimal number of genetic clusters (K) without providing population metadata.

### Instructions:
	
	Use find.clusters() from the adegenet package on the genlight object to evaluate values of K from 1 to 5 using Bayesian Information Criterion (BIC).
	
	Plot BIC vs. K and identify the optimal K value (the "elbow" of the curve).
	
	Run DAPC using dapc() with the inferred optimal K.
	
	Create a stacked barplot of individual cluster assignment probabilities (a structure-like plot) and compare whether the inferred genetic clusters match the geographic sampling labels in samples2.txt






############################

# PART I. Theoretical Background: Coalescent vs. Concatenation

## Concatenation (Supermatrix)
	
	How it works: All gene alignments are pasted end-to-end into a single supermatrix. Maximum Likelihood (e.g., IQ-TREE) or Bayesian methods then infer a single tree topology under a unified or partitioned substitution model.
	
	Core Assumption: Assumes all loci share a single underlying phylogenetic history.
	
	Pros:
	High statistical power; combining loci increases total signal to resolve deep or fast-evolving nodes.
	Computationally streamlined compared to full Bayesian multispecies coalescent approaches.
	
	Cons:
	Ignores gene tree heterogeneity caused by Incomplete Lineage Sorting (ILS).
	Can produce inflated bootstrap support values (100% confidence) for incorrect topologies, especially in rapid radiation zones where ILS is pervasive.


## Multispecies Coalescent (MSC) & ASTRAL
	
	How it works: Gene trees are inferred independently for each locus. A coalescent-based method (e.g., ASTRAL/w-ASTRAL) then finds the species tree topology that maximizes the count of shared sub-trees (quartets) across all input gene trees.
	
	Core Assumption: Explicitly models ILS under the Multispecies Coalescent (MSC) framework.
	
	Pros:
	Statistically consistent in the presence of high ILS.
	Robust against gene tree discordance caused by deep coalescent events.
	
	Cons:
	Sensitive to gene tree estimation error (e.g., poorly resolved or noisy individual loci).
	Requires a sufficient number of unlinked loci to reconstruct true species relationships.

## How ASTRAL Works & Quartet Frequencies

## ASTRAL breaks every unrooted gene tree into sets of 4-taxon sub-trees (quartets). For any set of 4 taxa {A, B, C, D} there are exactly three possible unrooted topologies:
	
```bash
	Q1 ((A, B), (C, D)) Main topology (concordant with the inferred species tree)
	
	Q2 ((A, C), (B, D))  Alternative topology 1 (discordant)
	
	Q1 ((A, D), (B, C))  Alternative topology 2 (discordant)

```

## When running ASTRAL with -u 2, the program calculates the relative frequency of these three configurations Q1 + Q2 + Q3 = 1 across all gene trees for every internal node.

## Diagnostic Patterns in Pie Charts:

```bash
	High Dominance (Q1 ~ 1.0) High concordance across loci; strong support for the inferred species node.
	
	Classic ILS (Q1 > Q2 ~ Q3) Under neutral ILS, the two alternative discordant topologies (q_2 and q_3) should occur with roughly equal frequencies.
	
	Introgression / Hybridization / Systematic Error (Q2 >> Q3) A significant skew between alternative frequencies indicates processes beyond neutral ILS, such as gene flow, introgression, or paralogy.

```

## The data used in this tutorial come from: 


Barrett C.F., Freudenstein J.V., Skibicki S.V.**, Sinn B.T., Chung S.-W., Hsu T.-C., Liao W., Lee S.Y., Luo Y.-B., Yukawa T., Suetsugu K. 2025. Phylogenomics and intergenomic conflict in a challenging orchid clade (Calypsoinae): monophyly of Corallorhiza, paraphyly of Oreorchis, and resurrection of Kitigorchis. Botanical Journal of the Linnean Society. boae092. https://doi-org.wvu.idm.oclc.org/10.1093/botlinnean/boae092. 

(Paper is also in repository and on eCampus)




# Install software with conda 

```bash
conda activate /home/cfb0001/miniforge3/envs/bio-tools
conda install -c conda-forge iqtree aster seqkit iqtree amas
```

# Check out the options for iqtree3 and wastral (coalescent analysis weighted by branch support and branch length)

```bash
wastral -h
iqtree3 -h
```

## Download the data from the google drive link in eCampus and drag all the files into your working directory

```bash

Dataset 1 -- 5 fasta alignments
6487_paralogs_no_chimeras_mafft_seqkit_trim.fasta
6295_paralogs_no_chimeras_mafft_seqkit_trim.fasta
6051_paralogs_no_chimeras_mafft_seqkit_trim.fasta
5716_paralogs_no_chimeras_mafft_seqkit_trim.fasta
5596_paralogs_no_chimeras_mafft_seqkit_trim.fasta

Dataset 2 -- 273 fasta alignments in a folder:
trimmed_aligned_bestparalog

```
# Run iqtree3 with a loop over the five alignments

```bash
d /to/your/data

# Run IQ-TREE on each alignment using GTR+G+I model and 10 threads, and 1000 ultrafast bootstrap replicates
for fasta in *_paralogs_no_chimeras_mafft_seqkit_trim.fasta; do
    iqtree -s "$fasta" -m GTR+G+I -T 10 -B 1000 --prefix "${fasta%.fasta}"
done
```

# Combine the 5 newly generated gene trees into a single file. The "contree" files are the bootstrap consensus trees, so we will stick them into a single multi-tree file

```bash
cat *_paralogs_no_chimeras_mafft_seqkit_trim.contree > subset_5_genes.treefile
```

# Aster coalescent analysis

# Run ASTRAL on the 5-gene tree file

```bash
astral4 -i subset_5_genes.treefile -t 10 -o subset_5_wastral.tre

# verbose
astral4 -i subset_5_genes.treefile -t 10 -u 2 -o subset_5_wastral_verbose.tre
```

# Concatenate alignment files side-by-side into a single supermatrix

```bash
seqkit concat *_paralogs_no_chimeras_mafft_seqkit_trim.fasta > concatenated_supermatrix.fasta
```

# Run IQ-TREE on the concatenated supermatrix

```bash
iqtree -s concatenated_supermatrix.fasta -m GTR+G+I -T 10 -B 1000 --prefix concatenated_analysis
```


# Folder with the fasta alignments (pass -S to iqtree3): trimmed_aligned_bestparalog

# Hold on, this might take a while and make your computer's fans run!

```bash
iqtree3 -S trimmed_aligned_bestparalog --prefix iqtree_bestparalog -m GTR+G+I -B 1000 -T 30
```

# Now, run ASTRAL on the resulting treefile (coalescent analysis)

```bash
astral4 -i iqtree_bestparalog.treefile -t 10 -o iqtree_bestparalog_wastral.tre
# verbose
astral4 -i iqtree_bestparalog.treefile -t 10 -u 2 -o iqtree_bestparalog_wastral_verbose.tre
```

# Concatenate all 272 alignments into a single supermatrix

```bash
AMAS.py concat -i trimmed_aligned_bestparalog/*.fasta -f fasta -d dna -u fasta -o concatenated_supermatrix.fasta
```

# Build concatenated tree
```bash
iqtree3 -s concatenated_supermatrix.fasta -m GTR+G+I -B 1000 -T 30 --prefix concatenated_supermatrix
```

# Do some cleaning up:

```bash


# 1. Clean the 5-gene and 272-gene ASTRAL species trees (basic & verbose)
sed 's/fastp-//g' subset_5_wastral.tre > tree_5gene_astral.tre
sed 's/fastp-//g' subset_5_wastral_verbose.tre > tree_5gene_astral_verbose.tre

sed 's/fastp-//g' iqtree_bestparalog_wastral.tre > tree_272gene_astral.tre
sed 's/fastp-//g' iqtree_bestparalog_wastral_verbose.tre > tree_272gene_astral_verbose.tre

# 2. Clean the 5-gene and 272-gene Supermatrix maximum likelihood trees
sed 's/fastp-//g' concatenated_analysis.treefile > tree_5gene_supermatrix.tre
sed 's/fastp-//g' concatenated_supermatrix.treefile > tree_272gene_supermatrix.tre


```

# PART II. Now switch to Rstudio:

## Install packages

```{r}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("ggtree", "treeio"))
install.packages(c("tidyverse", "scatterpie", "ape"))
```


## Load packages

```{r}
library(tidyverse)
library(ape)
library(ggtree)
library(treeio)
```

## Code for plotting trees with supportvalues (R objects p1-4)

```{r}
outgroup_taxon <- "Brassavola-glauca_S40"

plot_rooted_tree <- function(tree_file, title_text) {
  # 1. Read tree using ape
  tr <- read.tree(tree_file)
  
  # 2. Root tree on outgroup
  if (outgroup_taxon %in% tr$tip.label) {
    tr <- root(tr, outgroup = outgroup_taxon, resolve.root = TRUE)
  }
  
  # 3. Align node.label vector length to prevent tree mismatch warnings
  num_nodes <- tr$Nnode
  if (!is.null(tr$node.label)) {
    if (length(tr$node.label) < num_nodes) {
      tr$node.label <- c(tr$node.label, rep("", num_nodes - length(tr$node.label)))
    } else if (length(tr$node.label) > num_nodes) {
      tr$node.label <- tr$node.label[1:num_nodes]
    }
  }

  # 4. Base tree plot - suppress fortify() deprecation warnings
  p <- suppressWarnings(
    ggtree(tr) +
      geom_tiplab(size = 3, fontface = "italic") +
      theme_tree2() +
      labs(title = title_text)
  )
  
  # 5. Extract and print internal node support labels
  p <- p + 
    geom_text2(
      aes(subset = !isTip & !is.na(label) & label != "", label = label),
      hjust = 1.2, 
      vjust = -0.4, 
      size = 2.8, 
      color = "darkblue"
    )
    
  # 6. Dynamically set x-axis buffer for long taxon tip labels
  p <- p + xlim(0, max(p$data$x, na.rm = TRUE) * 1.35)
  
  return(p)
}

# Run plotting pipeline cleanly
p1 <- plot_rooted_tree("tree_5gene_astral.tre", "5-Gene w-ASTRAL Species Tree")
p2 <- plot_rooted_tree("tree_5gene_supermatrix.tre", "5-Gene Concatenated Supermatrix (ML)")
p3 <- plot_rooted_tree("tree_272gene_astral.tre", "272-Gene w-ASTRAL Species Tree")
p4 <- plot_rooted_tree("tree_272gene_supermatrix.tre", "272-Gene Concatenated Supermatrix (ML)")

# Display trees
print(p1)
print(p2)
print(p3)
print(p4)
```


## Now, use the verbose astral output to plot the frequency of quartets concordant and discordant with each node.

```{r}
library(tidyverse)
library(ape)
library(ggtree)

plot_astral_quartets <- function(tree_file, title_text, outgroup = "Brassavola-glauca_S40") {
  
  # 1. Read raw text string
  raw_str <- paste(readLines(tree_file, warn = FALSE), collapse = "")

  # 2. Extract q1, q2, q3 values directly from the ASTRAL comments
  astral_comments <- str_extract_all(raw_str, "'\\[.*?\\]'")[[1]]

  q_table <- tibble(comment = astral_comments) %>%
    mutate(
      q1_raw = as.numeric(str_extract(comment, "(?<=q1=)[0-9\\.e-]+")),
      q2_raw = as.numeric(str_extract(comment, "(?<=q2=)[0-9\\.e-]+")),
      q3_raw = as.numeric(str_extract(comment, "(?<=q3=)[0-9\\.e-]+"))
    ) %>%
    mutate(
      q1 = pmax(0, q1_raw),
      q2 = pmax(0, q2_raw),
      q3 = pmax(0, q3_raw)
    )

  # 3. Clean Newick string and read tree
  clean_newick <- gsub("'\\[.*?\\]'", "", raw_str)
  tr <- read.tree(text = clean_newick)

  # 4. Root tree on outgroup
  if (outgroup %in% tr$tip.label) {
    tr <- root(tr, outgroup = outgroup, resolve.root = TRUE)
  }

  # 5. Build base ggtree plot
  p <- suppressWarnings(
    ggtree(tr) + 
      geom_tiplab(size = 3, fontface = "italic") +
      theme_tree2() +
      labs(title = title_text, subtitle = "Pie charts: q1 (Main), q2 (Alt 1), q3 (Alt 2)")
  )

  # 6. Align internal plot nodes with parsed quartet data table
  internal_nodes <- p$data %>% filter(!isTip)
  
  # Rooting creates an unannotated root node at the bottom of the tree.
  # Prepend an NA row to q_table so the 43 ASTRAL annotations align perfectly with internal nodes 2:44
  if (nrow(q_table) < nrow(internal_nodes)) {
    pad_diff <- nrow(internal_nodes) - nrow(q_table)
    pad_rows <- tibble(comment = rep(NA, pad_diff), 
                       q1_raw = NA, q2_raw = NA, q3_raw = NA, 
                       q1 = NA, q2 = NA, q3 = NA)
    q_padded <- bind_rows(pad_rows, q_table)
    quartet_df <- bind_cols(internal_nodes, q_padded)
  } else {
    quartet_df <- bind_cols(internal_nodes, q_table[1:nrow(internal_nodes), ])
  }

  # Filter out NAs for pie chart generation
  quartet_df_clean <- quartet_df %>% filter(!is.na(q1) & !is.na(q2) & !is.na(q3))

  # 7. Convert quartet values into a list of pie charts for ggtree
  pie_colors <- c("q1" = "#2b5c8f", "q2" = "#d95f02", "q3" = "#7570b3")
  pies <- nodepie(quartet_df_clean, cols = c("q1", "q2", "q3"), 
                  color = pie_colors, alpha = 0.9)

  # 8. Overlay pies directly onto tree nodes
  p_final <- inset(p, pies, width = 0.03, height = 0.03)

  # 9. Construct a clean legend using dummy points
  legend_data <- tibble(
    x = max(p$data$x, na.rm = TRUE),
    y = max(p$data$y, na.rm = TRUE),
    Quartet = factor(c("q1 (Main Topology)", "q2 (Alternative 1)", "q3 (Alternative 2)"),
                     levels = c("q1 (Main Topology)", "q2 (Alternative 1)", "q3 (Alternative 2)"))
  )

  p_final <- p_final + 
    geom_point(data = legend_data, aes(x = x, y = y, color = Quartet), alpha = 0, size = 0) +
    scale_color_manual(
      values = c("q1 (Main Topology)" = "#2b5c8f", 
                 "q2 (Alternative 1)" = "#d95f02", 
                 "q3 (Alternative 2)" = "#7570b3"),
      name = "Quartet Frequencies"
    ) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 4))) +
    theme(
      legend.position = c(0.85, 0.25),
      legend.background = element_rect(fill = "white", color = "gray80"),
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9)
    ) +
    xlim(0, max(p$data$x, na.rm = TRUE) * 1.45)

  return(p_final)
}

# Run plotting pipeline on both trees
pie_plot_5 <- plot_astral_quartets("tree_5gene_astral_verbose.tre", "5-Gene ASTRAL Quartet Support")
pie_plot_272 <- plot_astral_quartets("tree_272gene_astral_verbose.tre", "272-Gene ASTRAL Quartet Support")

# Display final 272-gene plot
print(pie_plot_272)
```


# Interpretation Questions

## 1. Comparing Sampling Scale (5 Loci vs. 272 Loci):

Compare the 5-gene and 272-gene ASTRAL species trees. How do the node support values and quartet pie charts (Q1-3) change as the number of loci increases? Why are 5 loci insufficient for summary coalescent methods?

## 2. Diagnosing Incomplete Lineage Sorting (ILS):

Examine a node in the 272-gene ASTRAL tree that exhibits significant discordance (where Q1 < 60%). Look at the relative proportions of Q2 and Q3. Are Q2 and Q3 approximately equal, or is one significantly larger than the other? 

What biological process does this pattern suggest?

## 3. Concatenation vs. Coalescent Conflicts:

Identify any nodes where the 272-gene Maximum Likelihood supermatrix tree (IQ-TREE) conflicts with the 272-gene ASTRAL species tree. Does the supermatrix tree show 100% Ultrafast Bootstrap support for a node that exhibits high quartet discordance in ASTRAL? Explain why supermatrix analyses can yield high support for incorrect topologies in the presence of ILS.

## 4. Taxonomic implications:

Can you identify a genus in the trees that appears to be paraphyletic? Which is it, and how is it discussed in the Bot J Linn Soc paper?




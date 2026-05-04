# The following scripts were used for the analysis of the manuscript 
# "Microbiome restructuring and network shifts, rather than pathogen presence, 
# underlie conilon coffee stem canker". Packages ae cited briefly 
# (e.g. Oksanen et al., 2017), for full reference citation, please refer to
# the References section of the manuscript. 

# For practial purposes, the following scripts will be explained only for 
# fungi since the same tools were used to examine bacterial data. Metadata, 
# counts and taxonomy tables are included in the present repository.

# Accumulation curves using iNEXT (Hsieh & Chao, 2016). Example to calculate and
# plot curves by Susceptibility:

setwd("./")
library(iNEXT)

df1 <- read.csv("fungi_long.csv", 
                header = T) # data should be in long format (metadata, counts and taxonomy)

rootmatrix.suscep <- xtabs(Count ~ taxon_id + Susceptibility, data = df1)
rootmatrix.suscep <- as.data.frame.matrix(rootmatrix.suscep)
fungirare.1 <- iNEXT(rootmatrix.suscep, q = 0, datatype = "abundance")

plot.roots.suscep <- ggiNEXT(inext.suscep, type = 1) +
  labs(y="ASV") +
  labs(x= "Sequences") +
  scale_color_manual(values = c("#B2DF8A","#CAB2D6","#B15928")) +
  scale_x_continuous(
    labels = label_comma(),              
    breaks = breaks_pretty(n = 6)        
  ) +
  theme_classic() +
  theme(
    legend.text = element_text(size = 14),
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 13),
    axis.text = element_text(size = 12, color = "black")
  )

plot.roots.suscep

# Relative abundance. 

library(tidyverse)
library(RColorBrewer)
library(microeco)

# Creating microeco object to plot relative abundance graphics for fungi

otu_table <- read.csv("counts-fungi.csv", row.names = 1)

tax_table <- read.csv("fungi-taxo.csv", row.names = 1)

metadata <- read.csv("metadata.csv", row.names = 1)

# Check if OTU IDs match
otu_ids_in_otu_table <- rownames(otu_table)
otu_ids_in_tax_table <- rownames(tax_table)

# Check if Sample IDs match
sample_ids_in_otu_table <- colnames(otu_table)
sample_ids_in_metadata <- rownames(metadata)

# Align metadata table to OTU table
metadata <- metadata[sample_ids_in_otu_table, , drop = FALSE]

# Align taxonomy table to OTU table
tax_table <- tax_table[otu_ids_in_otu_table, , drop = FALSE]

# Check alignment
all(rownames(tax_table) == rownames(otu_table))  # Should return TRUE
all(rownames(metadata) == colnames(otu_table))  # Should return TRUE

# Create the microtable object

fungi <- microtable$new(
  otu_table = otu_table,    
  tax_table = tax_table,    
  sample_table = metadata   
)

# Calculate and plot relative abundance for phylum

abund_obj <- trans_abund$new(
  dataset = fungi,               
  taxrank = "Phylum",             
  groupmean = "Sample",  
  use_percentage = TRUE          
)

relab.1 <- abund_obj$plot_bar() +
  scale_fill_brewer(palette = "Set3") +
  geom_bar(stat = "identity", width = 0.5) +
  coord_flip() +
  theme_light() +
  theme(
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 13),
    axis.text.y = element_text(color = "black", size = 12),
    axis.text.x = element_text(color = "black", size = 12),
    legend.text = element_text(color = "black", size = 12),
    legend.title = element_blank()
  ) 

relab.1
ggsave(plot = relab.1, 
       filename = "fungal-phylum-relab.jpg", 
       width = 7, height = 5, units = "in", dpi = 900)


# Linear model for differential abundance analysis, "LinDA" (Lahti et al., 2022)
# for this analyzes, datasets were aplit by age (tissues from plants 
# under and over 4 years old)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(tibble)
  library(purrr)
  library(readr)
  library(stringr)
  library(MicrobiomeStat)
})

# Configuration
alpha_q <- 0.05

# ---------- I/O helpers ----------
read_metadata <- function(path) {
  md <- read.csv(path, sep = ";", header = TRUE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  stopifnot(all(c("Sample", "Tissue", "Susceptibility") %in% colnames(md)))
  
  md <- md %>%
    mutate(
      Sample = as.character(Sample),
      Tissue = factor(Tissue),
      Susceptibility = factor(Susceptibility)
    ) %>%
    distinct(Sample, .keep_all = TRUE)
  
  rownames(md) <- md$Sample
  md
}

read_counts <- function(path) {
  ct <- read.csv(path, header = TRUE, check.names = FALSE)
  stopifnot("Sample" %in% colnames(ct))
  
  # Input format has a leading index column; drop it and keep Sample IDs.
  ct <- ct %>% select(-1)
  ct$Sample <- as.character(ct$Sample)
  rownames(ct) <- ct$Sample
  
  mat <- ct %>%
    select(-Sample) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.data.frame(check.names = FALSE)
  
  rownames(mat) <- rownames(ct)
  
  # LinDA expects feature x sample.
  mat_t <- t(as.matrix(mat))
  mode(mat_t) <- "numeric"
  as.data.frame(mat_t, check.names = FALSE)
}

normalize_asv <- function(x) {
  str_replace(as.character(x), "^ASV_", "")
}

# ---------- LinDA model helpers ----------
run_linda_one <- function(counts, metadata, formula_str, apply_prevalence_filter = TRUE) {
  shared <- intersect(colnames(counts), rownames(metadata))
  if (length(shared) < 4) stop("Too few matched samples between counts and metadata")
  
  counts2 <- counts[, shared, drop = FALSE]
  metadata2 <- metadata[shared, , drop = FALSE]
  
  # Optional filter used in age-split workflows to reduce sparse-feature noise.
  if (apply_prevalence_filter) {
    keep_features <- rowSums(counts2 > 0, na.rm = TRUE) >= 3
    counts2 <- counts2[keep_features, , drop = FALSE]
    if (nrow(counts2) == 0) stop("No ASVs left after prevalence filter (>=3 samples)")
  }
  
  linda(
    feature.dat = counts2,
    meta.dat = metadata2,
    feature.dat.type = "count",
    formula = formula_str,
    p.adj.method = "BH",
    alpha = alpha_q
  )
}

tidy_from_linda_output <- function(fit, kingdom, tissue_panel = NA_character_) {
  imap_dfr(fit$output, function(df, term) {
    as.data.frame(df) %>%
      rownames_to_column("feature") %>%
      transmute(
        ASV_feature = feature,
        ASV = normalize_asv(feature),
        term = term,
        coef = .data$log2FoldChange,
        p = .data$pvalue,
        q = .data$padj,
        baseMean = .data$baseMean,
        lfcSE = .data$lfcSE,
        stat = .data$stat,
        df = .data$df,
        reject = .data$reject,
        kingdom = kingdom,
        tissue_panel = tissue_panel
      )
  })
}

# Build exact within-tissue pairwise contrasts requested by user.
run_target_contrasts <- function(counts, metadata, kingdom, apply_prevalence_filter = TRUE) {
  run_one_pair <- function(tissue_name, level_a, level_b, ref_level, contrast_label) {
    md_sub <- metadata %>%
      filter(Tissue == tissue_name, Susceptibility %in% c(level_a, level_b)) %>%
      mutate(Susceptibility = relevel(factor(Susceptibility), ref = ref_level))
    
    fit <- run_linda_one(
      counts = counts,
      metadata = md_sub,
      formula_str = "~ Susceptibility",
      apply_prevalence_filter = apply_prevalence_filter
    )
    
    target_term <- paste0("Susceptibility", setdiff(c(level_a, level_b), ref_level))
    tidy_from_linda_output(fit, kingdom = kingdom, tissue_panel = tissue_name) %>%
      filter(term == target_term) %>%
      mutate(contrast = contrast_label)
  }
  
  bind_rows(
    run_one_pair("Stem",  "Asymptomatic", "Symptomatic", "Symptomatic", "Asymptomatic vs Symptomatic"),
    run_one_pair("Roots", "Asymptomatic", "Symptomatic", "Symptomatic", "Asymptomatic vs Symptomatic"),
    run_one_pair("Stem",  "Resistant",    "Symptomatic", "Symptomatic", "Resistant vs Symptomatic"),
    run_one_pair("Roots", "Resistant",    "Symptomatic", "Symptomatic", "Resistant vs Symptomatic")
  ) %>%
    mutate(
      contrast = factor(contrast, levels = c("Asymptomatic vs Symptomatic", "Resistant vs Symptomatic")),
      tissue_panel = factor(tissue_panel, levels = c("Stem", "Roots"))
    )
}

# ---------- Plot + export helpers ----------
make_volcano <- function(df, out_png, title_txt, labels_per_side = 5) {
  pdat <- df %>%
    filter(!is.na(coef), !is.na(q), !is.na(p)) %>%
    mutate(
      sig = q <= alpha_q,
      y = -log10(pmax(q, 1e-300)),
      label_name = ifelse(is.na(Genus) | Genus == "", ASV_feature, Genus)
    )
  
  # Label only significant points, split by effect direction, prioritize largest |log2FC|.
  label_df <- pdat %>%
    filter(sig, coef != 0) %>%
    mutate(direction = ifelse(coef > 0, "positive", "negative")) %>%
    group_by(tissue_panel, contrast, direction) %>%
    arrange(desc(abs(coef)), p, .by_group = TRUE) %>%
    slice_head(n = labels_per_side) %>%
    ungroup()
  
  g <- ggplot(pdat, aes(x = coef, y = y, color = sig)) +
    geom_point(alpha = 0.7, size = 1.2, position = position_jitter(width = 0.03, height = 0.03, seed = 1)) +
    geom_hline(yintercept = -log10(alpha_q), linetype = 2, color = "grey50") +
    geom_text_repel(
      data = label_df,
      aes(label = label_name),
      size = 2.8,
      max.overlaps = 20,
      box.padding = 0.3,
      point.padding = 0.3,
      min.segment.length = 0,
      segment.color = "grey40",
      segment.size = 0.25,
      color = "black",
      force = 1.2,
      max.iter = 10000,
      seed = 1
    ) +
    scale_color_manual(values = c(`TRUE` = "#d62728", `FALSE` = "grey60")) +
    facet_grid(tissue_panel ~ contrast, scales = "free_x") +
    labs(
      title = title_txt,
      x = "Effect size (log2FoldChange)",
      y = "-log10(FDR q-value)",
      color = "q <= 0.05"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", strip.background = element_rect(fill = "grey95"), panel.grid.minor = element_blank())
  
  ggsave(filename = out_png, plot = g, width = 16, height = 9, dpi = 450)
}

run_workflow <- function(tag, apply_prevalence_filter = TRUE, out_prefix = NULL, label_sizes = c(5, 10)) {
  if (is.null(out_prefix)) out_prefix <- tag
  
  md <- read_metadata(sprintf("metadata_%s.csv", tag))
  b_counts <- read_counts(sprintf("bacteria_counts_%s.csv", tag))
  f_counts <- read_counts(sprintf("fungi_counts_%s.csv", tag))
  
  tidy_b <- run_target_contrasts(b_counts, md, "Bacteria", apply_prevalence_filter)
  tidy_f <- run_target_contrasts(f_counts, md, "Fungi", apply_prevalence_filter)
  
  tax_b <- read.csv("tax_bacteria_100.csv", header = TRUE, check.names = FALSE) %>% mutate(ASV = as.character(ASV))
  tax_f <- read.csv("tax_fungi_100.csv", header = TRUE, check.names = FALSE) %>% mutate(ASV = as.character(ASV))
  
  out_b <- tidy_b %>% left_join(tax_b, by = "ASV")
  out_f <- tidy_f %>% left_join(tax_f, by = "ASV")
  out_all <- bind_rows(out_b, out_f)
  
  write_csv(out_all, sprintf("linda_%s_combined_with_taxonomy.csv", out_prefix))
  write_csv(out_all %>% filter(!is.na(q), q <= alpha_q), sprintf("linda_%s_combined_significant_q05.csv", out_prefix))
  
  b_only <- out_all %>% filter(kingdom == "Bacteria")
  f_only <- out_all %>% filter(kingdom == "Fungi")
  
  for (n in label_sizes) {
    suffix <- sprintf("top%d_lfcsig", n)
    if (!apply_prevalence_filter) suffix <- paste0("no_filter_", suffix)
    
    make_volcano(
      b_only,
      out_png = sprintf("LinDA_%s_bacteria_volcano_%s.png", out_prefix, suffix),
      title_txt = sprintf("LinDA %s: Bacteria", out_prefix),
      labels_per_side = n
    )
    make_volcano(
      f_only,
      out_png = sprintf("LinDA_%s_fungi_volcano_%s.png", out_prefix, suffix),
      title_txt = sprintf("LinDA %s: Fungi", out_prefix),
      labels_per_side = n
    )
  }
  
  invisible(out_all)
}

build_top10_tables <- function() {
  pick_top10 <- function(df, kingdom_name, age_tag) {
    df %>%
      filter(kingdom == kingdom_name, !is.na(coef), !is.na(q), !is.na(p), q <= 0.05, coef != 0) %>%
      mutate(direction = ifelse(coef > 0, "positive", "negative")) %>%
      group_by(tissue_panel, contrast, direction) %>%
      arrange(desc(abs(coef)), p, .by_group = TRUE) %>%
      slice_head(n = 10) %>%
      ungroup() %>%
      mutate(
        age = age_tag,
        reference = paste(tissue_panel, "Symptomatic"),
        representation_vs_reference = case_when(
          coef > 0 ~ "overrepresented relative to reference",
          coef < 0 ~ "underrepresented relative to reference",
          TRUE ~ "no difference relative to reference"
        )
      ) %>%
      transmute(
        ASV,
        age,
        tissue = tissue_panel,
        term,
        coef,
        p,
        q,
        baseMean,
        lfcSE,
        stat,
        df,
        reject,
        Kingdom,
        Phylum,
        Class,
        Order,
        Family,
        Genus,
        Species,
        reference,
        representation_vs_reference
      )
  }
  
  A <- read_csv("linda_A_combined_with_taxonomy.csv", show_col_types = FALSE)
  B <- read_csv("linda_B_combined_with_taxonomy.csv", show_col_types = FALSE)
  
  bac <- bind_rows(pick_top10(A, "Bacteria", "A"), pick_top10(B, "Bacteria", "B")) %>% distinct()
  fun <- bind_rows(pick_top10(A, "Fungi", "A"), pick_top10(B, "Fungi", "B")) %>% distinct()
  
  write_csv(bac, "top10_age_split_bacteria_table.csv")
  write_csv(fun, "top10_age_split_fungi_table.csv")
  
  dir.create("coffee_disease+fig", showWarnings = FALSE)
  file.copy("top10_age_split_bacteria_table.csv", "coffee_disease+fig/top10_age_split_bacteria_table.csv", overwrite = TRUE)
  file.copy("top10_age_split_fungi_table.csv", "coffee_disease+fig/top10_age_split_fungi_table.csv", overwrite = TRUE)
}

# ---------- Execution ----------
# Age-split workflows with prevalence filter and top5/top10 label variants.
run_workflow("A", apply_prevalence_filter = TRUE, out_prefix = "A", label_sizes = c(5, 10))
run_workflow("B", apply_prevalence_filter = TRUE, out_prefix = "B", label_sizes = c(5, 10))

# All-ages combined no-filter workflow with top5/top10 variants.
run_workflow("ALL", apply_prevalence_filter = FALSE, out_prefix = "ALL", label_sizes = c(5, 10))

# Build requested age-split top10 tables.
build_top10_tables()

# Collect key outputs in one folder.
dir.create("coffee_disease+fig", showWarnings = FALSE)
out_files <- c(
  "LinDA_A_bacteria_volcano_top5_lfcsig.png",
  "LinDA_A_fungi_volcano_top5_lfcsig.png",
  "LinDA_B_bacteria_volcano_top5_lfcsig.png",
  "LinDA_B_fungi_volcano_top5_lfcsig.png",
  "LinDA_A_bacteria_volcano_top10_lfcsig.png",
  "LinDA_A_fungi_volcano_top10_lfcsig.png",
  "LinDA_B_bacteria_volcano_top10_lfcsig.png",
  "LinDA_B_fungi_volcano_top10_lfcsig.png",
  "LinDA_ALL_bacteria_volcano_no_filter_top5_lfcsig.png",
  "LinDA_ALL_fungi_volcano_no_filter_top5_lfcsig.png",
  "LinDA_ALL_bacteria_volcano_no_filter_top10_lfcsig.png",
  "LinDA_ALL_fungi_volcano_no_filter_top10_lfcsig.png",
  "top10_age_split_bacteria_table.csv",
  "top10_age_split_fungi_table.csv"
)

invisible(file.copy(out_files, file.path("coffee_disease+fig", out_files), overwrite = TRUE))
message("compile_linda_outputs.R complete")

# Classic community analysis using Vegan by Oksanen et al., 2017 and 

library(vegan)
library(tidyverse)
library(RColorBrewer)
library(gridExtra)
library(ggrepel)
library(RVAideMemoire)

df1 <- read.csv("fungi_counts_100_t.csv", header = T, check.names = F, row.names = 1)

metadata <- read.csv("metadata.csv", header = T)

df.hellinger <- decostand(df1, "hellinger")

dist.hell <- dist(df.hellinger)

# PERMANOVA by tissue susceptibility

a.1 <- adonis2(dist.hell~ Tissue * Susceptibility, data = metadata, permutations = 5000)
a.1

# betadisper or homogeneity dispersion by tissue susceptibility

b.1 <- betadisper(dist.hell, metadata$Tissue_Susceptibility)
b.1

permutation.b1 <- permutest(b.1, permutations = 5000)
permutation.b1

# PERMANOVA with adonis.II from RVAideMemoire package (https://cran.r-project.org/web/packages/RVAideMemoire/index.html)
permanova.ii.a4 <- adonis.II(dist.hell~Susceptibility + Age, 
                             data = metadata)
permanova.ii.a4

# NMDS 

fungi.counts <- read.csv("fungi_counts.csv", header = T, check.names = F, row.names = 1)

metadata <- read.csv("metadata.csv", header = T)

df.hellinger <- decostand(fungi.counts, "hellinger")
df.names <- df[,1]

# Calculate the Bray-Curtis distance matrix
bray_dist <- vegdist(df.hellinger, method = "bray")

# Perform NMDS
nmds <- metaMDS(fungi.counts, distance = "bray", k = 2, trymax = 100)

# Print the NMDS results
print(nmds) 

# Get NMDS site scores (samples)
nmds_scores <- as.data.frame(vegan::scores(nmds, display = "sites"))

# Check dimensions
dim(nmds_scores)           # Should match number of samples
dim(metadata)       # Should also match number of samples

# Combine if dimensions match
nmds_fungi_3d <- cbind(metadata, nmds_scores)

write.csv(nmds_fungi_3d, "nmds_fungi_100.csv")

tissueSuces.pal <- c("#B2DF8A","#CAB2D6","#B15928",
                     "#1F78B4","#8DD3C7","#FB8072")

tissue.shape <- c(16,15)

nmds_plot1 <- ggplot(nmds_fungi_3d, aes(x = NMDS1, y = NMDS2, color = Tissue_Susceptibility, shape = Tissue)) +
  geom_point(size = 3) +
  scale_color_manual(values = tissueSuces.pal) +
  scale_shape_manual(values = tissue.shape) +
  theme_bw() +
  theme(axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        legend.text = element_text(size = 11),
        axis.text = element_text(size = 11),
        legend.title = element_blank(), 
        legend.position = "top") +
  labs(x = "NMDS1", y = "NMDS2")
nmds_plot1

# Indicator species analysis (multilevel pattern analysis) (De Cáceres et al., 2012)
# This analysis were done by tissue, comparing the different categories in susceptibility,
# for which, the datasets have to be split into those categories:

library(indicspecies)

# Example comparing fungi from Resistant and Symptomatic roots:

counts2 <- read.csv("asv_root_Res_Sym.csv", header = T, check.names = F)
taxa2 <- read.csv("tax_fungi.csv")
metadata2 <- read.csv("metadata_Res_Sym.csv", header = T)

# Ensure that the row names of counts1 match the sample names in metadata1
rownames(counts2) <- metadata2$sample

# Perform the multipatt analysis
# Assuming you want to classify species based on a grouping variable in metadata1, e.g., "Group"
grouping_variable <- metadata2$Susceptibility
multipatt_result2 <- multipatt(counts2[,-1], grouping_variable, func = "r.g", control = how(nperm = 9999))

# Print the multipatt results
print(multipatt_result2)

# Build a tidy data frame from the multipatt object
sig <- multipatt_result2$sign # table of stats and p-values for each species/pattern
comb <- multipatt_result2$comb # matrix mapping 'index' -> group combination
grp_names <- colnames(comb)

# Create a readable pattern label for each row (e.g., "Res+Sym")
pattern <- vapply(sig$index,
                  function(i) paste(grp_names[comb[i, ] == 1], collapse = "+"),
                  character(1))

# Assemble final data frame; keep species names as a column
res_df <- cbind(
  species = rownames(sig),
  pattern = pattern,
  sig
)

# Save only significant results (alpha = 0.05)
res_sig <- subset(as.data.frame(res_df), p.value <= 0.05)
write.csv(res_sig, "multipatt_fungi_root_Res_Sym_sig05.csv", row.names = FALSE)

# Multinomial species classification (vegan)

counts2 <- read.csv("fungi_root_Res_Sym.csv", header = T, check.names = F, row.names = 1)
taxa2 <- read.csv("tax_fungi_100.csv")
metadata2 <- read.csv("metadata_Res_Sym.csv", header = T)

clam_result_2 <- clamtest(counts2[,-1], group = metadata2$Susceptibility, alpha = 0.05, specialization = 0.8)

# Summarize the CLAM test results
summary(clam_result_2)

clam.result.df2 <- as.data.frame(clam_result_2)
write.csv(clam.result.df2, "clam_Res_Sym_fungi_root.csv")

# Microbial Networks. For these analyzes, bacterial and fungal count data were
# merged into one file. The package Netcomi (Peschel et al., 2021) was used.
# The networks were calculated by tissue, for each susceptibility category. 
# The following example shows how to build the network for the symptomatic roots:

library(BiocManager)
library(NetCoMi)
library(tidyverse)
library(phyloseq)

# Import OTU count data
otu_table <- read.csv("counts_bac_fungi.csv", check.names = F, row.names = 1) #importing data
otu_table <- otu_table(otu_table, taxa_are_rows = TRUE) #creating the phyloseq otu table

# Import sample data
sample_data <- read.csv("metadata_root.csv", row.names = 1)
sample_data <- sample_data(sample_data)

# Import taxonomic data
tax_table <- read.csv("taxo_bac_fungi.csv", check.names = F, row.names = 1)
# Convert data frame to character matrix
tax_table <- as.matrix(tax_table)
# Create taxonomic table
tax_table <- tax_table(tax_table)

# Check sample names in otu_table
sample_names(otu_table)
# Check sample names in sample_data
sample_names(sample_data)

taxa_names(tax_table)

# Combine into a phyloseq object
root.ps <- phyloseq(otu_table, sample_data, tax_table)

sym <- phyloseq::subset_samples(root.ps,
                                Susceptibility == "Symptomatic")

sym_genus  <- tax_glom(sym,  taxrank = "Genus")

make_genus_labels <- function(ps, rank = "Genus", fallback = TRUE) {
  if (!rank %in% colnames(tax_table(ps))) stop("Rank not present in tax_table")
  g <- as.character(tax_table(ps)[, rank])
  # fallback: use existing taxa_names where genus is NA/empty
  missing <- is.na(g) | g == "" 
  if (any(missing) && fallback) g[missing] <- taxa_names(ps)[missing]
  # make unique labels to avoid conflicts when plotting
  taxa_names(ps) <- make.unique(g)
  ps
}

sym_genus  <- make_genus_labels(sym_genus,  "Genus")

net_sym <- netConstruct(sym_genus,
                        filtTax = "highestFreq",
                        filtTaxPar = list(highestFreq = 50),
                        filtSamp = "none",
                        measure = "spearman",
                        measurePar = list(),
                        normMethod = "clr",
                        zeroMethod = "none",
                        sparsMethod = "threshold",
                        thresh = 0.7,
                        verbose = 3, 
                        seed = 123456
)

# plot

jpeg("heatmap_estimated_assoc_sym_50.jpg", width = 17000, height = 9600, res = 900)
plotHeat(net_sym$assoMat1, textUpp = "none", textLow = "none")
dev.off()

props_sym <- netAnalyze(net_sym, 
                        centrLCC = TRUE,
                        clustMethod = "cluster_fast_greedy",
                        hubPar = "eigenvector",
                        weightDeg = FALSE,
                        normDeg = FALSE)
summary(props_sym)








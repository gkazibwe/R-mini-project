# ==================================================================
# Differential gene expression analysis using DESeq2 on GSE129522
# Author: Kazibwe George 2025/HD07/25965U
# ==================================================================

# Load necessary libraries
BiocManager::install("apeglm")

library(DESeq2)
library(GEOquery)
library(tidyverse)
library(readxl)
library(stringr)
library(apeglm)
library(EnhancedVolcano)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)

# ===================================================================
# 1. METADATA GENERATION
# ===================================================================
gse <- getGEO("GSE129522", GSEMatrix = TRUE)
metadata <- pData(phenoData(gse[[1]]))

metadata_clean <- metadata %>%
  dplyr::select(title, geo_accession) %>%
  dplyr::mutate(
    # FIX: Check for "AS1842856" OR "1uM" to identify treated samples
    condition = ifelse(grepl("AS1842856|1uM", title, ignore.case=TRUE), 
                       "Treated", "Control"),
    
    # Extract donor ID
    donor = str_extract(title, "Donor\\s*[0-9]+"),
    
    # Extract timepoint
    time = ifelse(grepl("12h", title), "12h", "48h")
  )

# Verify the fix: You should now see "Treated" in the output below
print(head(metadata_clean))

# Set factors
metadata_clean$condition <- factor(metadata_clean$condition, 
                                   levels = c("Control", "Treated"))
metadata_clean$donor <- factor(metadata_clean$donor)

# Filter for 12h only
metadata_12h <- metadata_clean %>% filter(time == "12h")


# ===================================================================
# 2. COUNT MATRIX GENERATION
# ===================================================================
data_12h <- read_excel("GSE129522_RNA-Seq-AS1842856vsDMSO-12h.xls")

# Convert to dataframe
raw_counts_12h <- as.data.frame(data_12h)

# Rename the first column to "gene_id" for easier handling
colnames(raw_counts_12h)[1] <- "gene_id"

# FIX: Aggregate duplicate genes
# If a gene appears twice, we sum their counts. 
# This handles the duplicates causing your error.
raw_counts_12h <- raw_counts_12h %>%
  group_by(gene_id) %>%
  summarise(across(everything(), sum)) %>%
  ungroup()

# Now set row names safely
raw_counts_12h <- as.data.frame(raw_counts_12h)
rownames(raw_counts_12h) <- raw_counts_12h$gene_id
raw_counts_12h <- raw_counts_12h[, -1] # Remove the gene_id column

# Round to integers
raw_counts_12h <- round(raw_counts_12h)


# Principal component analysis**  
# This helps to visualize how samples group together.

# Transform counts for data visualization (removes dependence of variance on mean)
vsd_12h <- vst(dds_12h, blind=FALSE)

# Calculate PCA data
pcaData <- plotPCA(vsd_12h, intgroup=c("condition", "donor"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

# Plot using ggplot2
ggplot(pcaData, aes(PC1, PC2, color=condition, shape=donor)) +
  geom_point(size=4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) + 
  ggtitle("PCA Plot: 12h Samples") +
  theme_bw() +
  scale_color_manual(values=c("Control"="#999999", "Treated"="#E69F00"))


# ===================================================================
# 3. ALIGNMENT
# ===================================================================

# Update the key function to recognize "1uM" as Treated
get_key <- function(text_vector) {
  donor_num <- str_extract(text_vector, "(?<=Donor\\s?)[0-9]+")
  # FIX: Check for 1uM here too
  treatment <- ifelse(grepl("AS1842856|1uM", text_vector, ignore.case=TRUE), "Treated", "Control")
  return(paste0("Donor", donor_num, "_", treatment))
}

# Generate Keys
meta_keys <- get_key(metadata_12h$title)
count_keys <- get_key(colnames(raw_counts_12h))

# Check Keys
print(data.frame(Meta=meta_keys, Counts=count_keys))

# Reorder Metadata
if (all(count_keys %in% meta_keys)) {
  metadata_12h_ordered <- metadata_12h[match(count_keys, meta_keys), ]
  rownames(metadata_12h_ordered) <- colnames(raw_counts_12h)
  message("Alignment Successful!")
} else {
  stop("Keys do not match.")
}


# ===================================================================
# 4. RUN DESEQ2
# ===================================================================
dds_12h <- DESeqDataSetFromMatrix(countData = raw_counts_12h,
                                  colData = metadata_12h_ordered,
                                  design = ~ donor + condition)


# 1. Run the Statistical Model
dds_12h <- DESeq(dds_12h)

# 2. Extract Results
# We compare Treated vs Control
res_12h <- results(dds_12h, contrast = c("condition", "Treated", "Control"))

# 3. Apply Shrinkage for Visualization
# (Optional but recommended: removes noise from low-count genes)
res_LFC <- lfcShrink(dds_12h, coef="condition_Treated_vs_Control", type="apeglm")

# 4. Create a Dataframe of Significant Genes
# Filter: Adjusted p-value < 0.05 AND Log2 Fold Change > 1 (or < -1)
sig_genes <- as.data.frame(res_12h) %>%
  filter(padj < 0.05 & abs(log2FoldChange) > 1) %>%
  arrange(padj)

# View top 5 upregulated and downregulated genes
print("Top Upregulated:")
print(head(sig_genes %>% filter(log2FoldChange > 0), 5))

print("Top Downregulated:")
print(head(sig_genes %>% filter(log2FoldChange < 0), 5))


# ==================================================================
# 5. VISUALIZATION
# ==================================================================

# A.Volcano Plot
# This visualizes the significance and magnitude of changes. 
# We label the top genes automatically.
EnhancedVolcano(res_12h,
                lab = rownames(res_12h),
                x = 'log2FoldChange',
                y = 'padj',
                title = 'Volcano Plot: AS1842856 vs DMSO (12h)',
                subtitle = 'Differential Expression Analysis',
                pCutoff = 0.05,
                FCcutoff = 1.0,
                pointSize = 3.0,
                labSize = 5.0,
                colAlpha = 1,
                legendPosition = 'right')


# B. Heatmap of Top DEGs
# This shows if the expression patterns are consistent across donors.

# 1. Select Top 20 Significant Genes
top20_genes <- rownames(head(sig_genes, 20))

# 2. Get Normalized Counts (Variance Stabilized)
vsd <- vst(dds_12h, blind = FALSE)
mat <- assay(vsd)[top20_genes, ]

# 3. Standardize rows (Z-score) so colors represent relative deviation
mat_scaled <- t(scale(t(mat)))

# 4. Annotation Bar (Shows Treatment and Donor on top of heatmap)
df_anno <- as.data.frame(colData(dds_12h)[, c("condition", "donor")])

# 5. Plot
pheatmap(mat_scaled, 
         annotation_col = df_anno, 
         show_rownames = TRUE, 
         main = "Top 20 DEGs (Z-Score)",
         cluster_cols = TRUE) # This should cluster "Treated" separate from "Control"

# ===================================================================
# 6. FUNCTIONAL ENRICHMENT (PATHWAY ANALYSIS)
# ===================================================================
# This answers the biological "So what?" question. 
# We check which Gene Ontology (GO) Biological Processes are overrepresented.

# 1. Prepare Gene List (Map Symbols to Entrez IDs)
# We use the list of ALL significant genes (up and down)
genes_to_test <- rownames(sig_genes)

entrez_ids <- bitr(genes_to_test, 
                   fromType="SYMBOL", 
                   toType="ENTREZID", 
                   OrgDb="org.Hs.eg.db")

# 2. Run GO Enrichment
ego <- enrichGO(gene          = entrez_ids$ENTREZID,
                OrgDb         = org.Hs.eg.db,
                ont           = "BP",      # Biological Process
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                readable      = TRUE)      # Converts IDs back to Symbols in result

# 3. Dotplot Visualization
dotplot(ego, showCategory=15, title="Enriched Biological Processes (12h)")

# =====================================================================
# 7. FINAL CLEAN-UP
# =====================================================================
write.csv(sig_genes, file="DESeq2_Results_12h_Significant.csv")
message("Analysis Complete. Results saved.")


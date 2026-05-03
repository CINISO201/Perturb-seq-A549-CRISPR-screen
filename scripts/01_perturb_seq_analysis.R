# =============================================================================
# Perturb-seq Analysis of 45-Gene CRISPR Screen in A549 Cells
# Author: Ciniso Shabangu, Ph.D.
# Date: 2025
# =============================================================================

# Load libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

# Set working directory (UPDATE THIS PATH)
setwd('/Users/sly/Downloads/NEW')

# Load data
expression_data <- Read10X('sample_feature_bc_matrix/')
gene_expression <- expression_data$`Gene Expression`
gRNA_counts <- expression_data$`CRISPR Guide Capture`

# Create Seurat object
a549 <- CreateSeuratObject(counts = gene_expression, project = 'A549_Perturb')
a549[['CRISPR']] <- CreateAssayObject(counts = gRNA_counts)

# Load gRNA assignments
protospacer_calls <- read.csv('crispr_analysis/protospacer_calls_per_cell.csv')

# Map guides to target genes
feature_ref <- read.csv('SC3_v3_NextGem_DI_CellPlex_CRISPR_A549_30K_A549_Small_Pool_v2_No_Treatment_count_feature_reference.csv')

guide_to_gene <- feature_ref %>%
    filter(feature_type == 'CRISPR Guide Capture') %>%
    select(id, target_gene_name)

protospacer_calls$gene_target <- guide_to_gene$target_gene_name[
    match(protospacer_calls$feature_call, guide_to_gene$id)
]

# Add to Seurat metadata
gRNA_map <- protospacer_calls %>%
    select(cell_barcode, gene_target) %>%
    distinct(cell_barcode, .keep_all = TRUE)

rownames(gRNA_map) <- gRNA_map$cell_barcode
a549$assigned_target <- gRNA_map[colnames(a549), 'gene_target']

# Quality control
a549[['percent.mt']] <- PercentageFeatureSet(a549, pattern = '^MT-')
a549_filtered <- subset(a549, 
    subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 20)

# Normalize and reduce dimensions
a549_filtered <- NormalizeData(a549_filtered)
a549_filtered <- FindVariableFeatures(a549_filtered, nfeatures = 2000)
a549_filtered <- ScaleData(a549_filtered)
a549_filtered <- RunPCA(a549_filtered, npcs = 30)
a549_filtered <- RunUMAP(a549_filtered, dims = 1:30)

# Calculate knockdown efficiency
targets <- unique(na.omit(a549_filtered$assigned_target))
targets <- targets[targets != 'Non-Targeting']

perturbation_results <- data.frame()
for(target in targets) {
    if(target %in% rownames(a549_filtered)) {
        target_cells <- a549_filtered$assigned_target == target
        control_cells <- a549_filtered$assigned_target == 'Non-Targeting'
        
        if(sum(target_cells) > 3) {
            expr <- GetAssayData(a549_filtered, assay = 'RNA')[target, ]
            lfc <- log2((mean(expr[target_cells]) + 0.01) / (mean(expr[control_cells]) + 0.01))
            p_val <- wilcox.test(expr[target_cells], expr[control_cells])$p.value
            
            perturbation_results <- rbind(perturbation_results, data.frame(
                Target = target,
                Log2_FC = round(lfc, 3),
                P_Value = formatC(p_val, format = 'e', digits = 2),
                N_Cells = sum(target_cells)
            ))
        }
    }
}

# Save results
write.csv(perturbation_results, '../results/perturb_seq_results.csv', row.names = FALSE)
cat('Analysis complete! Top 5 knockdowns:\n')
print(head(perturbation_results[order(perturbation_results$Log2_FC), ], 5))

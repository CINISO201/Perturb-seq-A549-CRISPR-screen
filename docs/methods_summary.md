# Methods Summary: Perturb-seq Analysis

## Experimental Design

- Cell line: A549 lung carcinoma cells
- CRISPR library: 93 gRNAs targeting 45 genes
- Platform: 10x Genomics Single Cell CRISPR Screening
- Cells sequenced: 2,979 total, 1,773 passing QC

## Quality Control

- Filters: nFeature_RNA > 200, nFeature_RNA < 6000, percent.mt < 20%
- Genes detected: ~2,000-5,000 per cell

## Knockdown Efficiency Calculation

Log2FC = log2((mean expression in target cells + 0.01) / (mean expression in control cells + 0.01))

## Key Results

### Top Knockdowns

| Target | Log2FC | P-Value | Efficiency |
|--------|--------|---------|------------|
| KDM1A  | -5.30  | 2.86e-04 | 97% |
| CDKN3  | -4.23  | 9.09e-10 | 95% |
| H2AFY  | -4.02  | 1.07e-13 | 94% |

### KDM1A KO Transcriptome

- Upregulated genes: 734
- Downregulated genes: 80

### Activated Pathways (KDM1A KO)

| Pathway | Fold Enrichment | P-Value |
|---------|-----------------|---------|
| Axon guidance | 3.86 | 7.6e-06 |
| Focal adhesion | 3.03 | 3.6e-04 |
| Neural crest differentiation | 5.60 | 4.2e-06 |

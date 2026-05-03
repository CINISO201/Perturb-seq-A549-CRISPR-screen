# Perturb-seq Analysis of 45-Gene CRISPR Screen in A549 Cells

**Author:** Ciniso Shabangu, Ph.D.
**Date:** 2025
**Methods:** Single-cell Perturb-seq (10x Genomics)

## Overview

This repository contains a complete analysis pipeline for Perturb-seq data.

## Key Findings

- Most effective knockdown: KDM1A (Log2FC = -5.30, 97% reduction, p = 2.86e-04)
- Total perturbations analyzed: 45 genes
- Cells analyzed: 1,773 high-quality single cells
- KDM1A KO activates axon guidance, focal adhesion, and developmental pathways

## Top 5 Most Effective Knockdowns

| Target | Log2 FC | P-Value | Knockdown Efficiency |
|--------|---------|---------|---------------------|
| KDM1A  | -5.30   | 2.86e-04 | 97% |
| CDKN3  | -4.23   | 9.09e-10 | 95% |
| H2AFY  | -4.02   | 1.07e-13 | 94% |
| LMNA   | -3.75   | 3.55e-07 | 93% |
| PPIB   | -3.66   | 2.64e-20 | 92% |

## KDM1A KO Pathway Activation

KDM1A loss leads to activation of:

- Axon guidance (Fold Enrichment = 3.86, p = 7.6e-06)
- Focal adhesion (Fold Enrichment = 3.03, p = 3.6e-04)
- Neural crest differentiation (Fold Enrichment = 5.60, p = 4.2e-06)

## Requirements

Install required packages:

install.packages(c('Seurat', 'dplyr', 'ggplot2'))
BiocManager::install(c('clusterProfiler', 'org.Hs.eg.db'))

## Contact

Ciniso Shabangu, Ph.D. - shabangucinisos@gmail.com

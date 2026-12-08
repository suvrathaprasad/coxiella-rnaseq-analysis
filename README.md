# Coxiella RNAseq: Differential Expression and Functional Annotation Pipeline

A Nextflow pipeline for the downstream analysis of RNA-seq data from a sheep cell line grown in three culture models (2D, 3D hanging drop, 3D VitC) and infected with *Coxiella burnetii*. Reads are mapped to the sheep genome only. Alignment and quantification are done upstream with nf-core/rnaseq; this pipeline starts from the nf-core output and performs differential expression (DESeq2), functional enrichment (GO/KEGG/GSEA), summary tables and plots.

## Overview

1. **nf-core/rnaseq** (run separately, see "Step 0") - QC, trimming, STAR alignment, Salmon quantification
2. **DESEQ2** - differential expression between the culture models (`~ model`, 2D as reference)
3. **ENRICHMENT** - GO / KEGG over-representation analysis and GSEA
4. **TABLES** - flat, browsable TSV summaries
5. **PLOTS** - 15 plot sections; the data behind every plot is saved as RDS for later editing

## Experimental design

| Culture model | Label in samples | Role |
|---|---|---|
| 2D | `Mono` | control / reference level |
| 3D hanging drop | `HD` | compared with 2D |
| 3D VitC | `VitC` | compared with 2D |

- 4 biological replicates per model (12 samples), no timepoints.
- Contrasts: `HD_vs_2D`, `VitC_vs_2D`, `HD_vs_VitC`. A positive log2FC means higher in the first-named model.
- Infection status of all samples and possible batch effects between models are still to be confirmed with the collaborators.
- A candidate gene has padj < 0.05, |log2FC| > 1 and a mean normalized count >= 10 in either group.
- The `dpi` placeholder inherited from the mycoPCLS scripts is kept internally in file names only. It never appears in plots or tables.

## Key Features

- **Single conda environment** for all downstream steps
- **Nextflow orchestration** with `-resume`
- **Starts from nf-core output** (`deseq2.dds.RData` and the merged gene counts), so there is no alignment or counting in this pipeline
- **Human-ortholog annotation** for sheep (`org.Hs.eg.db`, KEGG `hsa`), using a precomputed annotation cache so compute nodes need no internet
- **Every plot section runs on its own**: a failure is logged to `plots/FAILED_SECTIONS.txt` and the remaining sections still run

## Installation

### Prerequisites
- [Mamba](https://mamba.readthedocs.io/) or [Conda](https://conda.io/projects/conda/en/latest/user-guide/install/index.html)
- Singularity (provided by the FLI HPC; only needed for the nf-core/rnaseq step)

### Setup
1. Clone this repository.
2. Create the conda environment:
   ```bash
   mamba env create -f coxiella-env.yaml
   ```
3. Activate it:
   ```bash
   conda activate coxiella
   ```
4. Build or point to the annotation cache (see "Annotation Cache").

## Usage

### Step 0: nf-core/rnaseq (run once, separately)
Run on the FLI HPC with Singularity and the FLI HPC config:
- nf-core/rnaseq release: `3.27`
- paired-end, strandedness `auto`
- aligner `star_salmon`, with the saved mycoPCLS STAR index passed via `--star_index`
- reference: sheep ARS-UI_Ramb_v3.0, Ensembl release 116

```bash
nextflow run nf-core/rnaseq \
  -c "NFCORE_CONFIG" \
  -params-file params_coxiella.yaml \
  -profile singularity \
  -resume
```

The two files used here are in `results/star_salmon/`:
- `deseq2_qc/deseq2.dds.RData`
- `salmon.merged.gene_counts.tsv`

### Step 1: this pipeline
Fill in the three paths in `params_coxiella.yaml`, then run from the activated environment:

```bash
nextflow run coxiella.nf \
  -c nextflow.config \
  -params-file params_coxiella.yaml \
  -resume
```

### Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--dds_rdata` | nf-core `deseq2.dds.RData` | required |
| `--gene_counts` | nf-core `salmon.merged.gene_counts.tsv` (gene names) | required |
| `--metadata` | `sample,model,replicate` table | `metadata_cox.csv` |
| `--species` | Species identifier (must match the R scripts) | `"sheep"` |
| `--annotation_cache` | Folder with `sheep_annotation_map.rds` and `kegg_hsa.rds` | required |
| `--outdir` | Base output directory | `results/coxiella` |

## Pipeline Stages

### 1. Differential expression (`DESEQ2`, `bin/run_deseq2.R`)
- Builds a fresh DESeqDataSet from nf-core's counts with design `~ model` (reference `2D`). Genes with fewer than 10 counts in at least 4 samples are removed.
- Runs the three contrasts and writes the SECTION_7 layout (exploratory table, candidate up and down tables per contrast) that the enrichment and plot scripts read.
- Also writes `DE_*.csv`, `normalized_counts.csv` and `dds.rds`.

### 2. Functional enrichment (`ENRICHMENT`, `bin/run_enrichment.R`)
- ORA and GSEA for GO and KEGG, per contrast and direction.
- Sheep genes are mapped to human orthologs (`org.Hs.eg.db`).
- Identical to the mycoPCLS script.

### 3. Tables (`TABLES`, `bin/run_tables.R`)
1. `1_master_candidate_genes` - all candidates across contrasts
2. `2_comparison_summary` - counts per contrast
3. `3_master_enrichment_ora` - all ORA hits
4. `4_gene_pathway_crosswalk` - gene-to-pathway mappings
5. `5_temporal_trajectories` - not used (no timepoints; block disabled)
6. `6_gsea_summary` - all GSEA results

### 4. Plots (`PLOTS`, `bin/run_plots.R`)
1. PCA of all samples (VST)
2. Heatmap of the top candidate genes per contrast
3. Volcano plot per contrast
4. Candidate-gene overlap (table + Venn), up and down
5. ORA dotplots (GO / KEGG)
6. GSEA NES heatmaps (KEGG, GO BP)
7. Most recurring enriched terms
8. Hub genes in the most enriched terms
9. Gene patterns (HD-, VitC-, 2D-specific, shared 3D, graded) and recurring genes
10. Response heatmap (log2FC across the three contrasts)
11. Enrichment maps (emapplot) of related GO terms
12. Genome-wide heatmap (VST row z-scores)
13. Venn diagrams of enriched GO and KEGG terms
14. GO treemaps (rrvgo)
15. Genome-wide heatmap, absolute expression (unscaled VST)

The data behind each plot is saved in `plots/plots_data/*.rds`. Editable settings (labels, colours, cutoffs, number of genes or terms per plot) are at the top of `bin/run_plots.R`.

Note: "common" and "specific" in plots 4, 7, 9 and 13 come from contrasts that share 2D, so they are not true per-model signatures.

## Output Structure
```
results/coxiella/
├── deseq2/
│   ├── SECTION_7/            # per-contrast exploratory and candidate tables
│   ├── deseq2_results/       # DE_*.csv, normalized_counts.csv, dds.rds
│   └── enrichment/           # ORA and GSEA results (GO / KEGG)
├── tables/                   # summary TSV files (1-6)
└── plots/                    # figures, overlap tables, plots_data/*.rds
```

## Annotation Cache
Compute nodes have no internet, so annotations are fetched once beforehand with `fetch_annotation_cache.R` from the mycoPCLS repository:
```bash
Rscript helpeR_scripts/fetch_annotation_cache.R sheep /path/to/annotation_cache
```
The cache holds the sheep Ensembl-Entrez-symbol map and the shared KEGG tables (`kegg_hsa.rds`). The same cache is reused here.

## Dependencies
See `coxiella-env.yml` for the complete conda environment, including:
- **Orchestration**: Nextflow, OpenJDK
- **Differential expression**: DESeq2, tximport, apeglm, PCAtools
- **Enrichment**: clusterProfiler, enrichplot, org.Hs.eg.db, KEGGREST, biomaRt
- **Visualization**: ggplot2, ggrepel, pheatmap, ComplexHeatmap, EnhancedVolcano, ggVennDiagram, rrvgo, treemap

## Related Scripts
Located in `bin/`:
- `bin/run_deseq2.R` - DESeq2 and SECTION_7 layout
- `bin/run_enrichment.R` - ORA and GSEA
- `bin/run_tables.R` - summary tables
- `bin/run_plots.R` - all plots

## Author
Developed by Suvi (Suvratha Jayaprasad), Postdoc at Friedrich-Loeffler-Institut (FLI) Jena.

# Bulk RNA-Seq Differential Expression & Pathway Analysis (`DESeq2` + `GSEA`)

An end-to-end bulk RNA-sequencing transcriptomics workflow spanning raw read retrieval, genome alignment, differential gene expression modeling (`DESeq2`), exploratory data visualization (`ggplot2`), and functional Gene Set Enrichment Analysis (`GSEA`) on human (`GRCh38`) RNA-seq data.

---

## 📋 Overview & Biological Context

This pipeline processes paired-end human bulk RNA-seq data (based on the *Guo et al., 2019* dataset) from raw FASTQ sequencing files to biological pathway interpretation. It demonstrates reproducible data wrangling, sample-level quality control, variance-stabilized clustering, differential expression hypothesis testing, and hallmark pathway enrichment.

---

## 🗂️ Repository Structure

```text
├── fastq_download.py               # Automated retrieval of raw FASTQ sequencing files
├── align_STAR.py                   # Splice-aware read alignment against human reference (GRCh38)
├── combine_STAR_output.py          # Aggregation of sample-level gene counts into a unified count matrix
├── bulk-rnaseq-analysis-guide.Rmd  # Core R Markdown analysis: QC, DESeq2 modeling, visualization & GSEA
├── raw_counts.csv                  # Combined gene-level raw count matrix across samples
├── qc.csv                          # Sample metadata and quality control metrics
├── GRCh38.p13_annotation.csv       # Ensembl-to-HGNC gene symbol annotation table
├── h.all.v7.0.symbols.gmt.txt      # MSigDB Hallmark gene sets for functional GSEA
├── images/figure-gfm/              # Rendered QC, PCA, heatmap, volcano, and GSEA figures
└── output/                         # Exported differential expression tables and enrichment results
```

---

## ⚙️ Workflow Stages

1. **Data Acquisition & Alignment (Python / CLI)**
   * Download raw sequencing reads (`fastq_download.py`).
   * Align reads to the `GRCh38` reference genome using `STAR` (`align_STAR.py`) and merge per-sample gene counts into `raw_counts.csv` (`combine_STAR_output.py`).

2. **Quality Control & Exploratory Analysis (R)**
   * Verify count matrix and sample metadata alignment (`qc.csv`).
   * Perform Variance Stabilizing Transformation (`vst`) to inspect sample clustering via **Principal Component Analysis (PCA)** and sample-to-sample correlation heatmaps.

3. **Differential Gene Expression Modeling (`DESeq2`)**
   * Filter low-abundance transcripts and fit negative binomial generalized linear models (`DESeq()`).
   * Map Ensembl gene IDs to HGNC gene symbols using `GRCh38.p13_annotation.csv`.
   * Visualize significantly differentially expressed genes via **Volcano Plots** and clustered expression **Heatmaps**.

4. **Functional Pathway Enrichment (`GSEA`)**
   * Rank genes by differential expression statistics and run Gene Set Enrichment Analysis against MSigDB Hallmark pathways (`h.all.v7.0.symbols.gmt.txt`) to identify enriched biological processes.

---

## 📊 Key Results & Visualizations

### Sample Clustering & Quality Control (PCA)
![PCA Plot](images/figure-gfm/pca-1.png)

### Differential Gene Expression (Volcano Plot & Heatmap)
![Volcano Plot](images/figure-gfm/volcano-1.png)
![Heatmap](images/figure-gfm/heatmap-1.png)

### Hallmark Pathway Enrichment (GSEA)
![GSEA Plot](images/figure-gfm/gsea-1.png)

---

## 🛠️ Tech Stack & Dependencies

* **Languages:** R, Python 3
* **Upstream Alignment & Processing:** `STAR`, `pandas`
* **Bioconductor & R Packages:** `DESeq2`, `ggplot2`, `pheatmap`, `dplyr`, `fgsea` / `clusterProfiler`, `rmarkdown`

---

## 🚀 Quick Start (Downstream R Analysis)

To reproduce the statistical modeling and figures locally without re-downloading raw FASTQ files:

```bash
# Clone the repository
git clone [https://github.com/Vower2993/bulk-rnaseq-deseq2-gsea-pipeline.git](https://github.com/Vower2993/bulk-rnaseq-deseq2-gsea-pipeline.git)
cd bulk-rnaseq-deseq2-gsea-pipeline
```

Open `bulk-rnaseq-analysis-guide.Rmd` in **RStudio**, ensure the required CRAN/Bioconductor packages are installed, and knit or run the chunks sequentially using `raw_counts.csv` and `qc.csv`.

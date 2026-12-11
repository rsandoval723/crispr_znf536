# Transcriptomic Profiling of *ZNF536* Knock-In (`ZNF536 KI/KI`) in Human SH-SY5Y Neuroblastoma Cells

End-to-end bulk RNA-seq pipeline quantifying gene-level transcriptional changes and pathway remodeling in homozygous *ZNF536* knock-in (`ZNF536_KI`) versus wild-type (`WT`) human SH-SY5Y cells ([PRJNA1301126](https://nih.gov) / [GSE304368](https://nih.gov)).

## Biological Overview
*ZNF536* encodes a zinc-finger transcription factor involved in neuronal differentiation and neuroendocrine development. Comparing homozygous `ZNF536 KI/KI` clones against `WT` controls in SH-SY5Y cells reveals:
* **265 significant differentially expressed genes (DEGs)** (`padj < 0.05` and `|log2FC| > 1`), with unchanged *ZNF536* mRNA abundance (`log2FC = +0.53`, `padj = 0.82`), consistent with a coding-sequence knock-in altering downstream regulatory activity rather than mRNA stability.
* **Activation of neurosecretory and vesicle trafficking programs:** Upregulation of catecholaminergic and dense-core granule markers (**`CHGA`**, `log2FC = +1.56`, `padj = 1.06e-12`; **`DBH`**, `log2FC = +1.30`, `padj = 4.39e-10`) alongside positive Gene Set Enrichment Analysis (GSEA) scores for **regulated exocytosis** (`GO:0045055`, `NES = +1.85`, `padj = 3.57e-3`), **secretory pathway regulation** (`GO:1903305`, `NES = +1.88`), and **small GTPase / GPCR signaling** (`GO:0090630`, `NES = +2.04`).
* **Suppression of mitochondrial bioenergetics and cytoskeletal remodeling:** Coordinated downregulation of **oxidative phosphorylation** (`GO:0006119`, `NES = -2.51`, `padj = 2.85e-8`) and **mitochondrial ATP synthesis** (`GO:0042776`, `NES = -2.60`), paired with downregulation of cytoskeletal components (**`ACTB`**, **`SPTBN1`**, **`MARCKS`**) and the neuroblastoma-associated lncRNA **`SNHG16`** (`log2FC = -1.99`, `padj = 1.13e-16`).

---

## Key Results & Figures

### Sample Clustering (PCA)
![PCA Plot](results/deseq2/pca_plot.png)

### Differential Gene Expression (`ZNF536_KI` vs. `WT`)
![Volcano Plot](results/deseq2/volcano_plot.png)

### Top 25 Differentially Expressed Genes
![Top 25 DEGs Heatmap](results/deseq2/top25_heatmap.png)

### Gene Set Enrichment Analysis (GO Biological Process)
![GSEA GO Biological Process Dotplot](results/enrichment/gsea_bp_dotplot.png)

---

## Dataset & Experimental Design
* **Organism / Cell Line:** *Homo sapiens* — SH-SY5Y neuroblastoma (`Illumina NovaSeq 6000`, `2 × 150 bp` paired-end)
* **BioProject / GEO:** `PRJNA1301126` / `GSE304368`

| SRA Run | GEO Accession | Genotype | Pipeline Label |
| :--- | :--- | :--- | :--- |
| `SRR34855648` | `GSM9149406` | `WT` | `WT` |
| `SRR34855647` | `GSM9149407` | `WT` | `WT` |
| `SRR34855646` | `GSM9149408` | `WT` | `WT` |
| `SRR34855645` | `GSM9149409` | `ZNF536 KI/KI` | `ZNF536_KI` |
| `SRR34855644` | `GSM9149410` | `ZNF536 KI/KI` | `ZNF536_KI` |
| `SRR34855643` | `GSM9149411` | `ZNF536 KI/KI` | `ZNF536_KI` |

---

## Pipeline Architecture
```text
crispr_znf536/
├── data/
│   ├── srr_list.txt                  # SRA run accessions (SRR34855643–SRR34855648)
│   ├── samples.csv                   # Sample metadata & condition mapping
│   └── SraRunTable.csv               # NCBI SRA Run Selector metadata
├── reference/                        # Symlinks to GRCh38 Salmon decoy-aware index & tx2gene.csv
├── scripts/
│   ├── 02_download_qc.sh             # SRA paired-end retrieval (fastq-dump) + FastQC / MultiQC
│   ├── 03_trim_and_quant.sh          # Adapter/quality trimming (Trim Galore!) + Salmon quantification
│   ├── 04_deseq2_analysis.R          # Gene-level summarization (tximport) + DESeq2 + PCA/Volcano/Heatmap
│   └── 05_pathway_enrichment.R       # GO over-representation & ranked GSEA (clusterProfiler)
└── results/
    ├── fastqc/                       # Raw & post-trim FastQC + aggregated MultiQC report
    ├── quants/                       # Sample-level Salmon quant.sf directories
    ├── deseq2/                       # Full DESeq2 results table, PCA, volcano plot, & DEG heatmap
    └── enrichment/                   # GO BP & GSEA results tables and enrichment dotplots
```

---

## Reproducing the Workflow

### 1. Environment Setup
All tools are managed via Conda (`bioconda` / `conda-forge`):
* **CLI Tools:** `sra-tools` (`fastq-dump`), `fastqc`, `multiqc`, `trim-galore`, `salmon`
* **R / Bioconductor:** `tximport`, `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `ggplot2`, `pheatmap`

### 2. Execution
Run each stage sequentially from the repository root:
```bash
# 1. Download paired-end FASTQs and generate raw QC reports
./scripts/02_download_qc.sh

# 2. Trim Illumina adapters (Phred >= 20), re-run FastQC, and quantify against GRCh38
./scripts/03_trim_and_quant.sh

# 3. Perform gene-level differential expression (ZNF536_KI vs. WT)
Rscript scripts/04_deseq2_analysis.R

# 4. Run GO Biological Process enrichment and ranked GSEA
Rscript scripts/05_pathway_enrichment.R
```

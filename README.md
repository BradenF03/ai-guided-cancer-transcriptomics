# An AI-Guided Introduction to Cancer Transcriptomics in R

## Project Overview

This project is a self-directed, AI-guided learning exercise in
bioinformatics and transcriptomic data analysis using publicly
available RNA sequencing data from human cancer cell lines.

The exercise explores transcriptional heterogeneity across ovarian
cancer, gynecologic comparison, and breast-derived cell lines,
with an emphasis on data quality, gene expression analysis,
annotation accuracy, and analytical reproducibility.

**Project designation:** AI-guided educational exercise, not
independent research. ChatGPT generated the analytical code,
methodological guidance, scientific interpretations, and report
narrative. I implemented the workflow in RStudio, reviewed the
outputs, and documented my learning experience.

## Learning Objectives

As a graduate with a B.S. in Biochemistry, Molecular and
Cellular Biology, I pursued this project to refresh the
computational skills I developed during my undergraduate
education and expand my familiarity with bioinformatics.

My interests in genetics, cancer biology, and biological data
interpretation motivated me to explore RNA sequencing analysis
and the computational methods used to investigate gene expression.

My long-term goal is to develop the proficiency necessary to
independently design, execute, interpret, and communicate similar
analyses of biologically relevant datasets.

## Dataset

- **Source:** NCBI Gene Expression Omnibus (GEO)
- **Accession:** [GSE114332](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114332)
- **Organism:** Homo sapiens
- **Data type:** RNA-seq gene-level counts
- **Cell lines:** 20
- **Original genomic features:** 58,219

The dataset was originally published in association with
the [GENAVi study](https://doi.org/10.1186/s12864-019-6073-7).

## Analytical Workflow

| Script | Purpose |
|---|---|
| 01_download_data.R | Public dataset retrieval |
| 02_quality_control.R | Data integrity and sample quality assessment |
| 03_filtering_normalization.R | Gene filtering and DESeq2 normalization |
| 04_exploratory_analysis.R | PCA, hierarchical clustering, and heatmaps |
| 05_gene_expression_analysis.R | Targeted gene expression analysis |
| 06_annotation_methodology_audit.R | Gene annotation and metadata verification |
| 07_functional_enrichment.R | Gene Ontology enrichment and sensitivity analysis |

## Skills and Methods Explored

- R programming and data manipulation
- Public genomic database navigation
- RNA-seq quality control
- Gene expression filtering and normalization
- Principal component analysis (PCA)
- Hierarchical clustering
- Gene expression visualization
- Ensembl and Entrez identifier mapping
- Gene Ontology enrichment analysis
- Analytical sensitivity assessment
- Scientific reporting using Quarto

## Selected Visualizations

### Principal Component Analysis

![Principal component analysis](figures/PCA_all_cell_lines.png)

### Highly Variable Gene Expression

![Gene expression heatmap](figures/Heatmap_top50_all_cell_lines_updated.png)

## Repository Structure

| Directory | Contents |
|---|---|
| data/ | Generated locally; excluded from version control |
| scripts/ | R analysis scripts |
| figures/ | Generated visualizations |
| results/ | Analytical output tables |
| report/ | Quarto report and scientific references |

## Computational Environment

- R 4.4.1
- RStudio
- Quarto
- GEOquery
- DESeq2
- ggplot2
- pheatmap
- AnnotationDbi
- org.Hs.eg.db
- clusterProfiler

## Reproducing the Analysis

Open the RStudio project and ensure that the required R packages
specified in the scripts are installed. Run the following
commands from the project root directory:

```r
source("scripts/01_download_data.R")
source("scripts/02_quality_control.R")
source("scripts/03_filtering_normalization.R")
source("scripts/04_exploratory_analysis.R")
source("scripts/05_gene_expression_analysis.R")
source("scripts/06_annotation_methodology_audit.R")
source("scripts/07_functional_enrichment.R")
```

Raw and intermediate datasets are excluded from version control
and are retrieved or generated during execution of the workflow.

### Reproducibility Validation

The analytical workflow was tested in a separate local
directory using a fresh R process.

- All seven analysis scripts completed successfully.
- All 37 expected result tables were regenerated.
- All 37 reproduced result tables agreed with the originals.
- All 16 expected figure files were regenerated.

Validation was conducted using the documented local R environment.
Reproducibility across different operating systems and package
versions has not been independently evaluated. Figure file
regeneration was verified, rather than pixel-level equivalence.

## Report and Learning Documentation

- [Full analytical report (HTML)](report/transcriptomics_report.html)
- [Quarto report source](report/transcriptomics_report.qmd)
- [Personal skills and learning log](SKILLS_AND_LEARNING_LOG.md)

The HTML report can be downloaded and opened in a web browser.

## AI Assistance and Contributions

This project was completed with extensive guidance from ChatGPT
as an educational exercise to develop familiarity with
bioinformatics workflows.

ChatGPT provided the analytical framework, code, scientific
interpretations, and report composition. My participation
involved implementing the workflow in RStudio, examining
computational outputs, troubleshooting errors with guidance,
and documenting the skills and concepts explored.

This repository represents a step in my professional development
toward independent computational biology and bioinformatics
research.

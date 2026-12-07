# Bulk RNA-seq differential expression

**Tasnim Ansari | M.S. Bioinformatics & Computational Biology, University of Maryland**

## Research question

How does loss of NPR-8 change the transcriptional response of *Caenorhabditis elegans* to PA14?

This portfolio documents the recorded results of BIOI611 Homework 4 using public dataset [GSE122544](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122544). The historical numerical results were transcribed from my course report; the portable R implementation is newly written supplementary code, not the original graded submission. No raw reads, instructor materials, original count matrices or internal HPC paths are redistributed.

## Experimental design

| Genotype | Exposure | Biological replicates |
|---|---|---:|
| Wild-type N2 | OP50 | 5 |
| Wild-type N2 | PA14 | 5 |
| npr-8(ok1439) mutant | OP50 | 5 |
| npr-8(ok1439) mutant | PA14 | 5 |

Twenty whole-animal libraries, paired-end sequencing, 24-hour exposure as recorded in deposited metadata.

## Final collaborative course analysis — November 2026

**Comparative Analysis of PA14 Infection Responses in Wild-Type and NPR-8 Mutant C. elegans**  
BIOI611 group project, University of Maryland: Tasnim Ansari, Deborah Effiong, and Shinko Soma.

The final group report used the same public GEO dataset and 2 × 2 design described above. It documents preprocessing with FastQC, MultiQC and Trim Galore; STAR alignment to WBcel235; RSeQC coverage analysis; DESeq2 interaction modeling; and DAVID GO/KEGG enrichment.

| Final group report metric | Reported value |
|---|---:|
| Libraries (five replicates per condition) | 20 |
| STAR uniquely mapped reads | 95.96–97.01% |
| PCA variance, infection-associated PC1 | 96% |
| Significant genotype-by-infection interactions (adjusted p < 0.05) | 4,807 |
| Positive / negative interactions | 2,238 / 2,569 |
| Top example, WBGene00019978: interaction log2 fold change | -1.43 |
| Top example: adjusted p-value | 7.32e-31 |

In the selected negative-interaction innate immune gene set, 133 of 141 genes increased in both genotypes but showed smaller induction in the mutant. All 64 selected positive-interaction spliceosome-associated genes decreased significantly in both genotypes, with smaller decreases in the mutant. These are relative responses to genotype-specific baselines, not evidence of altered splice isoforms or direct measures of host survival.

### Neuroimmunology context

The source study by [Sellegounder et al. (2019), Science Advances](https://doi.org/10.1126/sciadv.aaw4717) identified neuronal GPCR NPR-8 as a regulator of pathogen defense through cuticular collagen expression. The course reanalysis therefore addresses a neuroimmune signaling question using whole-animal transcriptomics. It does not directly measure neuronal activity, cell-specific expression, neural circuitry, or human brain function.

### Provenance and scope

The earlier historical analysis below and the final collaborative report are distinct documented results. Their mapping rates, interaction counts and enrichment procedures differ; the cause of those differences has not been independently reconciled. The final values above are report-derived, not independently reproduced by this repository's supplementary implementation. ### Course project archive

| Artifact | Provenance |
| --- | --- |
| [Final report (Word)](coursework/BIOI611_Final_Report.docx) | Original November 30 submitted attachment |
| [Final presentation (PowerPoint)](coursework/BIOI611_Final_Presentation.pptx) | Original November 30 submitted attachment, including figures |
| [Zaratan preprocessing and QC notebook](coursework/notebooks/01_zaratan_workflow.ipynb) | Public archival copy of December 7 emailed notebook |
| [R differential expression and enrichment notebook](coursework/notebooks/02_R_analysis.ipynb) | Public archival copy of December 7 emailed notebook |
| [Report text](coursework/final-project-report.txt) and [presentation transcript](coursework/final-presentation-transcript.txt) | Text extractions of November 30 submission |

All three collaborators are credited. The public notebook copies remove saved outputs, account identifiers and private paths; source cells and analysis logic are retained apart from these redactions. Configure local input files, software and HPC paths before running. Raw reads, original count matrices and standalone final result tables are not included. No new full pipeline execution or numerical reproduction is claimed. The supplementary R implementation below remains separate from these archival notebooks.

## Historical quality control and alignment

FastQC reported 45–46% GC across 40 FASTQ files; all passed adapter-content checks. Five R1 files failed per-base quality at base 1 only; all R2 files passed. Duplication flags were present in all 40 files and alone do not establish technical duplication. All 20 libraries were retained. STAR unique mapping ranged from 91.74% to 92.89%. Column 4 comprised 98.7–98.9% of counts summed across the two strand-specific columns; the historical analysis used reverse-stranded counts. The resulting matrix contained 46,926 genes and 20 libraries. Exact alignment parameters and reference release require recovery from original files.

## Historical differential expression

DESeq2 v1.50.2 modeled genotype, exposure and their interaction. The interaction tests the difference between the mutant and N2 PA14-versus-OP50 log2 fold changes, rather than a simple comparison of exposed samples.

| Metric | Reported value |
|---|---:|
| Genes with adjusted p-values | 15,425 |
| Significant interactions (adjusted p < 0.05) | 4,729 |
| Top gene | WBGene00019978 |
| Interaction log2 fold change | -1.44 |
| Adjusted p-value | 9.60e-31 |
| Base mean | 6,480 |

The top gene's mutant exposure-response ratio was approximately 0.37 times the N2 exposure-response ratio (2^-1.44).

## Historical functional enrichment

The reported analysis used 2,723 significant genes with GO Biological Process annotation and a tested, annotated background of 8,122 genes. Terms containing 10–500 background genes were tested using a one-sided hypergeometric test with Benjamini–Hochberg adjustment. Of 1,993 terms tested, 231 were significant.

| Biological process | Observed | Expected | Enrichment |
|---|---:|---:|---:|
| Defense response to other organism | 165 | 98.6 | 1.67 |
| Innate immune response | 158 | 93.5 | 1.69 |
| Sexual reproduction | 248 | 164.6 | 1.51 |
| Cell cycle process | 250 | 166.3 | 1.50 |
| Response to biotic stimulus | 211 | 135.1 | 1.56 |

The report suggests enrichment of immune, reproductive and cell-cycle processes among genes with differing exposure responses. Pooling positive and negative interactions prevents inference of the direction of immune change; whole-animal measurements do not identify the responsible tissue.

## Portable supplementary implementation

Run from the repository root with R and Bioconductor DESeq2 installed. Supply a tab-delimited manifest with columns sample, genotype (N2 or mutant), exposure (OP50 or PA14), and counts_file (path to a STAR ReadsPerGene.out.tab file). Verify sample identifiers, reference assembly, annotation release, and strand orientation before use. The importer intentionally selects column 4 for the historical study design; do not apply it indiscriminately to other libraries.

```bash
Rscript tests/test_helpers.R
Rscript R/run_deseq2.R samples.tsv results
```

The script writes interaction and significant-gene tables, a summary, MA plot and session information. The separate R/enrichment.R helper accepts a term-to-gene mapping, tested genes and significant genes. It tests all eligible terms, including zero-hit terms; annotation release and exact historical term universe must be matched for numerical reproduction.

## Validation and limitations

The historical results are documented in reports/ as transcribed summaries. They have not been independently reproduced from reads. Automated validation covers manifest design, synthetic STAR import and analytical hypergeometric calculations, not the full DESeq2 fit or biological conclusions. All helper assertions passed in [GitHub Actions run 47273231542](https://github.com/VenusQueen/RNAseq-Differential-Expression/actions/runs/47273231542). The portable workflow is a new implementation; no full real-data rerun or dependency lockfile is available.

References: [DESeq2](https://bioconductor.org/packages/DESeq2/), [STAR](https://github.com/alexdobin/STAR), [GEO GSE122544](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122544).

[Academic portfolio](https://venusqueen.github.io/projects.html#academic-projects)

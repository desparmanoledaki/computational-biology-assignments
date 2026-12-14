# Computational Biology (Assignments & Final Project)

This repository contains my work for the **Computational Biology (BIOL-315)** course. The assignments build complete Next-Generation Sequencing (NGS) analysis pipelines on real public data: from variant detection in bacteria, to the phylogeny of domesticated yeast strains, and finally to a combined **ChIP-seq + RNA-seq** study of the estrogen receptor α in the mouse mammary gland.

Every analysis was carried out in two parallel ways: as a **workflow on the Galaxy platform** ([usegalaxy.eu](https://usegalaxy.eu/) / [usegalaxy.org](https://usegalaxy.org/)) and as a **Bash script on the course's Linux server**. The written reports (in Greek) document each step, the tool parameters and the results.

### 1️⃣ Assignment 1: Mutation Detection in *Pseudomonas fluorescens*

Based on Long et al. (2018), *"Specificity of the DNA Mismatch Repair System (MMR) and Mutagenesis Bias in Bacteria"*, Molecular Biology and Evolution.

* **Data:** 6 paired-end whole-genome samples (SRR5901222, SRR5901223, SRR5901224, SRR5901226, SRR5901230, SRR5901246) from ENA project [PRJNA397203](https://www.ebi.ac.uk/ena/browser/view/PRJNA397203), comparing **Wild Type** strains with **MMR-deficient** strains. Reference genome: *P. fluorescens* SBW25 (NCBI, GCF_000009225.2).
* **Galaxy workflow:** quality filtering and adapter auto-detection with **fastp** (sliding-window quality cut on the 3' tail), followed by mapping with **BWA** on an index built from the reference, with Picard-style read groups.
* **Linux script (`assignment_1.sh`):** the same pipeline automated on the server, reading the sample IDs and download URLs from text files.
* **Biological questions from the paper:** why MMR-deficient strains carry ~150× more mutations than WT, why a 1000 bp deletion is not repaired by MMR (structural variant vs. single mismatches and 1–4 bp indels), what a high share of transversions says about a working MMR system, and why whole-genome sequencing is needed instead of Sanger sequencing of a single gene (statistical power and position-dependent mutation bias).

### 2️⃣ Assignment 2: Phylogeny of Wine vs. Flor Yeast Strains

* **Data:** *Saccharomyces cerevisiae* genomes from the **Genowine** project ([PRJEB6529](https://www.ebi.ac.uk/ena/browser/view/PRJEB6529)), with **Wine** and **Flor** strains, and *Saccharomyces paradoxus* (SRR3654599) as the **outgroup**.
* **Linux pipeline (`assignment_2.1.sh`):**
    * subsampling every sample to 250,000 read pairs,
    * indexing the **sacCer3** reference genome (UCSC) with `bwa index` and `samtools faidx`,
    * trimming with **fastp**, alignment with **BWA-MEM**,
    * `samtools fixmate`/`sort` and duplicate removal with `samtools markdup -r`,
    * variant calling with **FreeBayes** (diploid, `-p 2`) and filtering of SNPs with **bcftools** (QUAL > 20, DP > 10),
    * conversion of the VCF to an alignment with **vcf2phylip** and a **Maximum Likelihood** tree with **FastTree** (`-nt`), in Newick format.
* **Galaxy workflow:** the same preprocessing, then **VCF to distance** (pairwise genetic distance matrix) and **Distance to Tree** (Neighbor-Joining tree).
* **Results:** both trees were visualized in **iTOL**. In both approaches *S. paradoxus* is clearly separated as the outgroup, and the Wine and Flor strains form two distinct clusters, consistent with the domestication history of wine yeast. The ML and NJ trees agree on the overall structure, with small differences in the placement of individual strains.

### 3️⃣ Final Project: Mapping the Regulatory Network of the Estrogen Receptor α (ERα) *in vivo*

Integrative **ChIP-seq + RNA-seq** analysis of the data of Palaniappan et al. (2019), *"The genomic landscape of estrogen receptor α binding sites in mouse mammary gland"*, PLoS One 14(8): e0220311 (GEO: [GSE130032](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130032)).

**Biological question:** Where does ERα bind on the genome after a 2-hour treatment with 17β-estradiol (E2), and which of these binding events actually change gene expression? In other words, what is the **direct transcriptional targetome** of ERα?

* **Data:** mouse (*Mus musculus*) mammary gland, E2 vs. vehicle control.
    * **ChIP-seq (ERα):** 2 biological replicates + 1 input control (SRR8903672–677), single-end.
    * **RNA-seq:** 4 replicates per condition (SRR8928701–708), paired-end.
    * Reference genome **mm39** (UCSC) and **GENCODE vM38** annotation.
* **RNA-seq track:** fastp → **STAR** (splice-aware alignment, `--sjdbOverhang 99`) → **featureCounts** (`-s 2`, reverse stranded, per gene name) → **edgeR** (TMM normalization, quasi-likelihood F-test, CPM ≥ 1 in ≥ 4 samples) → up/down-regulated gene lists (FDR < 0.05) → **volcano plot** and **g:Profiler** Gene Ontology enrichment.
* **ChIP-seq track:** merging of the technical runs → fastp → **BWA-MEM** → **MACS2 callpeak** against the input control (`--nomodel --extsize 147`, q < 0.05) → reproducible peaks with **bedtools intersect** (rep1 ∩ rep2) → peak annotation with **ChIPseeker** (Galaxy) or **HOMER `annotatePeaks.pl`** (Linux).
* **Integration:** joining the annotated peaks with the significant DEGs and keeping genes with a peak within **50 kb of the TSS**, to separate direct targets from indirect effects.
* **Two pipelines compared:** a full-data analysis entirely in Galaxy, and a hybrid analysis (subsampled data processed on the Linux server, then continued in Galaxy).

**Key findings (full Galaxy analysis):**

| Metric | Galaxy (full data) | Linux + Galaxy (subsampled) | Paper |
|---|---|---|---|
| DEGs (FDR < 0.05) | 3,182 | 235 | 493 |
| Up / Down-regulated | 1,626 / 1,556 | 123 / 112 | ~220 / ~273 |
| Reproducible ChIP peaks | 28,346 | 944 | 6,237 |
| Direct ERα targets (\|TSS\| < 50 kb) | 1,227 | 19 | – |

* **ERα acts mainly as an enhancer-binding factor:** about 60% of the peaks lie outside promoters (intronic and intergenic regions).
* Classic ERα targets were recovered: **Greb1** (logFC +2.06) and **Pgr** (logFC +1.51). Greb1 appears among the direct targets, while Pgr is excluded by the 50 kb filter, which agrees with its ultra-distal enhancer (~70 kb) reported in the paper.
* **GO enrichment:** up-regulated genes are linked to lipid metabolism, extracellular matrix remodelling, angiogenesis and transcription regulation, while down-regulated genes point to negative feedback mechanisms.
* **Effect of sequencing depth:** subsampling sharply reduced the number of DEGs and peaks (and the variance explained by the first MDS dimension, from 43% to 18%). Strong signals such as Pgr survive, while weaker ones such as Greb1 are lost.

### 🛠️ Technologies Used

* **Galaxy** (usegalaxy.eu / usegalaxy.org) for the graphical, reproducible workflows.
* **Linux / Bash** scripting on the course server.
* **Quality control & alignment:** fastp, BWA / BWA-MEM, STAR, SAMtools.
* **Variant calling & phylogenetics:** FreeBayes, bcftools, vcf2phylip, FastTree, iTOL.
* **ChIP-seq:** MACS2, bedtools, ChIPseeker, HOMER.
* **RNA-seq:** featureCounts, **R / edgeR** (limma, statmod), g:Profiler.

### 📂 Repository Structure

```
├── Assignment_1/    # Report: P. fluorescens WT vs MMR-deficient pipeline (Galaxy + Linux)
├── Assignment_2/    # Report: Wine vs Flor yeast phylogeny (ML and NJ trees)
└── Final_Project/   # ERα ChIP-seq + RNA-seq integration
    ├── Final_Project_Assignment3_Manoledaki_tem3214.pdf   # Final report
    ├── Final_Presentation_BIOL-315_Manoledaki.pptx        # Presentation
    ├── raw_counts.txt                                     # featureCounts matrix (Linux pipeline)
    ├── ERa_peak_annotation.txt                            # HOMER annotation of the consensus peaks
    ├── SRR8928701_report.html                             # fastp QC report (example sample)
    ├── Volcano_plot_galaxy.pdf, volcano_plot_linux.pdf    # Volcano plots of both pipelines
    ├── Up-/Down-regulated_*.png                           # g:Profiler GO enrichment results
    └── edgeR_linux/                                       # edgeR output: DE table, MDS/BCV/QL/MD plots
```

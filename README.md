# Skin microbiome of rewilded laboratory mice: data and analysis code

Data tables and R code for the statistical analyses in

> **Environmental exposure and colony history jointly shape the skin microbiome of rewilded laboratory mice**. Chang S, et al. [JOURNAL / bioRxiv DOI], [YEAR].

Laboratory mice (C57BL/6J) were either kept in the vivarium ("Lab") or released into an outdoor enclosure
("Rewilded"). Ear skin was swabbed before release (Initial) and four weeks later (Final) in three cohorts
(A: 2024; B and C: 2025), and bacterial (16S rRNA gene, V1-V3) and fungal (ITS1) amplicons were sequenced.

Raw reads: NCBI Sequence Read Archive, BioProject **[PRJNAxxxxxxx]**. The `library_id` column of
`data/sample_metadata.csv` is the library name of each SRA record.

## Contents

```
data/      ASV count tables, taxonomy, sequences and sample metadata (the tables the paper's analyses start from)
code/      helpers.R and five R Markdown notebooks
results/   the tables the notebooks write (regenerated when the notebooks are run)
```

### data/

| File | Content |
|---|---|
| `sample_metadata.csv` | One row per sequenced library of the study (16S and ITS1), whether or not it was retained |
| `asv_counts_16S.csv.gz`, `asv_counts_ITS1.csv.gz` | Read counts, ASVs in rows and retained libraries in columns |
| `asv_taxonomy_16S.csv`, `asv_taxonomy_ITS1.csv` | Kingdom to Species for every ASV of the count table |
| `asv_sequences_16S.fasta`, `asv_sequences_ITS1.fasta` | ASV sequences |

Columns of `sample_metadata.csv`:

| Column | Meaning |
|---|---|
| `library_id` | Sequencing library; column name in the count tables |
| `marker` | `16S` or `ITS1` |
| `sample_name` | Sample the library was made from; the 16S and ITS1 libraries of one swab share it |
| `sample_type` | `skin`, `oral` (oral swabs of Rewilded mice, 2025), `soil` (16S) or `leaf` (ITS1) |
| `mouse_id` | M01-M52 as in Table S1; O1-O9 for the mice with oral swabs |
| `cohort` | Cohort A (2024), Cohort B or Cohort C (2025) |
| `group` | `Rewilded` or `Lab`. Assigned group of the mouse: at Initial, mice of both groups were still in the vivarium |
| `timepoint` | `Pre-acclimation` (Week -3, Cohort B only), `Initial` (Week -1) or `Final` (Week 4) |
| `sampling_week` | Week relative to release |
| `cage` | Vivarium cage, numbered 1-17 across the three cohorts (C01-C17 in Table S1) |
| `collection_date` | Date of the swab |
| `amplicon_ng_ul` | Amplicon concentration of the library (ng/µl) |
| `read_pairs_sequenced` | Read pairs before any filtering |
| `reads_analysed` | Reads of the library in the count table (0 if not retained) |
| `retained_for_analysis` | `TRUE` if the library passed filtering (at least 1,000 reads after all filters) |

Taxonomy: Greengenes2 2024.09 (16S) and UNITE 10.0 (ITS1), with blank ranks filled from BLAST where the
`blast_note` column says so. Rank prefixes (`p__`, `g__`) and database suffixes (`Bacillota_I`) are kept as assigned.

The count tables are the output of the read-processing pipeline described in the Supplementary Methods
(primer removal, DADA2, taxonomy, decontam, removal of plastid and non-target ASVs, minimum library size).
DADA2 was run per sequencing run, and the runs also held libraries of other studies, which are not part of this
release; the pipeline is therefore described in the Supplementary Methods and not included as code. The soil
libraries were sequenced in an earlier run and were matched to the skin ASVs by exact sequence; ASVs found only
in soil are named `Soil_ASV...`.

### code/

Run the notebooks from the `code/` folder (they read `../data` and write `../results`). Notebook 5 reads
a result of notebook 2; the others are independent.

| Notebook | Analysis | Paper |
|---|---|---|
| `01_composition.Rmd` | Relative abundances of phyla and genera; beta GLMMs of the major phyla | Tables S3, S4, S7, S8 |
| `02_differential_abundance.Rmd` | ALDEx2 on genera: Lab vs Rewilded at Final; between cohorts | Figs 2B, 4B, S1B-C, S5B |
| `03_beta_diversity.Rmd` | Aitchison PCA, within-mouse change, PERMANOVA, dispersion | Figs 3A-B, 5A-B; Tables S5, S9 |
| `04_alpha_diversity.Rmd` | Shannon, Gini-Simpson and observed ASVs: mixed models and contrasts | Figs 3C, 5C, S2A-C, S6A-C; Tables S6, S10 |
| `05_rewilded_exclusive_and_shared_asvs.Rmd` | Rewilded-exclusive ASVs; their share of the community; ASVs shared with oral swabs, soil and leaves | Figs 3D, 5D, S3, S4, S7, S8 |

`helpers.R` holds the functions the notebooks share (data loading, genus collapse, Aitchison distance, the
cage-restricted PERMANOVA and dispersion tests, the ALDEx2 wrapper, the detection rule for exclusive ASVs).

The notebooks compute the statistics and write them as tables; they do not draw the figures.
All notebooks except `02` run in about a minute each. `02` takes two to three hours on a laptop (ALDEx2 fits one model per
genus for each of 1,000 Monte Carlo instances).

## Software

R 4.5 with the packages `dplyr`, `tidyr`, `vegan`, `permute`, `glmmTMB`, `lme4`, `lmerTest`, `emmeans`, `pbkrtest`
and `ALDEx2` (Bioconductor). Each notebook ends with `sessionInfo()`; the versions used for the paper are listed
in the Supplementary Methods.

Random seeds are fixed in the code (permutation tests: 123; ALDEx2: 42). ALDEx2 results also depend on the order
of rows and columns of the count tables, so the tables should be used as supplied.

## Licence and citation

The code and data tables in this repository are released under the MIT License (see `LICENSE`).

Please cite the paper above and this repository's archived release: [ZENODO DOI].

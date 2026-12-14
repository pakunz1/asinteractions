# asinteractions

**Allele-specific modification of the gABC score for enhancer–gene interactions**

This repository contains the code of the bachelor thesis
*"Enabling allele-specific analysis of epigenome data"* (B.Sc. Bioinformatics, Goethe University Frankfurt).

[STARE](https://github.com/SchulzLab/STARE) predicts enhancer–gene interactions with the generalized
Activity-by-Contact (gABC) score, but it does not consider on which allele an enhancer is active.
asinteractions adds this information: it combines the gABC scores from STARE with the allelic ratios (AR)
of genes and enhancer peaks from [Allelome.PRO2](https://doi.org/10.1093/nar/gkaf912) and calculates
allele-specific scores with two approaches:

- **Approach 1 – Allelic Enhancer Activity Distance:** splits the gABC score of every interaction between
  the two alleles according to the AR of the enhancer and uses the difference between both alleles.
- **Approach 2 – Allelic Enhancer Counts per Gene:** counts the allele-specific enhancers of a gene and
  weights this count by their summed gABC scores.

Each approach exists in a **maternal/paternal** version (direction of the allelic effect) and an
**absolute** version (strength of the allelic effect only, which also includes repressive interactions).

---

## Contents

1. [Installation](#1-installation)
2. [Input](#2-input)
3. [Usage](#3-usage)
4. [Approaches](#4-approaches)
5. [Output](#5-output)
6. [Recommended cut-offs for classification](#6-recommended-cut-offs-for-classification)
7. [Limitations](#7-limitations)
8. [Repository structure](#8-repository-structure)
9. [References](#9-references)

---

## 1. Installation

```bash
git clone https://github.com/pakunz1/asinteractions.git
cd asinteractions
pip install -r requirements.txt
```

**Requirements:** Python ≥ 3.8, [numpy](https://numpy.org/), [pandas](https://pandas.pydata.org/)

---

## 2. Input

### 2.1 Workflow

![Workflow](docs/workflow.png)

*Merging, filtering and allele-specific modification of the STARE output. The STARE interactions are extended
with the number of enhancers per gene (from the GeneInfo file), the gene AR (via the Ensembl ID) and the peak AR (via the peak position). Interactions with gABC < 0.02 and
genes without an AR value are removed. The result is used for the two approaches.*

> **Important:** STARE and Allelome.PRO2 have to be run on the **same** RNA-seq and H3K27ac ChIP-seq data
> with the **same reference genome**. Otherwise genes and peaks cannot be matched.

### 2.2 Generating the input files

| Tool | Input data | Output used here |
|---|---|---|
| **STARE** | H3K27ac peak file (e.g. MACS2 narrowPeak), gene annotation (GTF) | `*_scoredInteractions.txt`, `*_GeneInfo.txt` |
| **Allelome.PRO2** | RNA-seq BAM + gene annotation (BED) + phased SNP file (BED) | `locus_table.txt` (genes) |
| **Allelome.PRO2** | H3K27ac ChIP-seq BAM + peak file (BED6) + phased SNP file (BED) | `locus_table.txt` (peaks) |

Run STARE **without** a gABC cut-off (`-t 0`), so that the cut-off can be set with asinteractions.

### 2.3 Required columns

All files are tab-separated text files with a header line. Compressed files (`.txt.gz`) can be used directly.

| Flag | File | Required columns |
|---|---|---|
| `--stare` | STARE scored interactions | `Ensembl ID`, `PeakID`, `ABC-Score` |
| `--geneinfo` | STARE GeneInfo | `Ensembl ID`, `#ENHANCER` |
| `--genes-ar` | Allelome.PRO2 locus table of the genes | `name`, `allelic_ratio` |
| `--peaks-ar` | Allelome.PRO2 locus table of the peaks | `chr`, `start`, `end`, `name`, `allelic_ratio` |

**Matching of the files**
- **GeneInfo:** the number of enhancers per gene (`#ENHANCER`) is matched to the STARE file via the full `Ensembl ID`.
- **Genes:** the version suffix of `Ensembl ID` is removed (`ENSMUSG00000025902.13` → `ENSMUSG00000025902`)
  and matched to `name` of the gene locus table.
- **Peaks:** `PeakID` in the STARE file has the format `chr:start-end` without the `chr` prefix
  (e.g. `1:4785420-4786031`). For the peak locus table, this ID is built from `chr`, `start` and `end`,
  so the peak coordinates must be identical in both files.

**Number of enhancers:** `nEnhancer_STARE` from the GeneInfo file counts all enhancers above the STARE cut-off `-t`
(with `-t 0`: all enhancers). The approaches use `nEnhancer`, which is counted after the gABC cut-off of this tool.
`nEnhancer_STARE` is added for information only.

### 2.4 Allelic ratio (AR)

The AR from Allelome.PRO2 ranges from 0 to 1 and gives the share of reads from allele 1.
In the F1 hybrids used in the thesis (C57BL/6J mother × CAST/EiJ father), allele 1 is maternal:

| AR | Class |
|---|---|
| ≥ 0.7 | maternal |
| 0.3 – 0.7 | biallelic |
| ≤ 0.3 | paternal |

Check which allele is allele 1 in your SNP file before interpreting maternal and paternal.

---

## 3. Usage

```bash
python as_scoring.py \
    --stare    scoredInteractions.txt \
    --geneinfo GeneInfo.txt \
    --genes-ar rna_locus_table.txt \
    --peaks-ar chip_locus_table.txt \
    --approach a2_mp \
    --output   results/approach2_mp \
    --gabc-cutoff 0.02 \
    --maternal-cutoff 0.7 \
    --paternal-cutoff 0.3
```

`python as_scoring.py --help` lists all options.

### 3.1 Flags

| Flag | Description | Default |
|---|---|---|
| `-s`, `--stare` | STARE scored interactions file | *required* |
| `-i`, `--geneinfo` | STARE GeneInfo file (number of enhancers per gene) | *required* |
| `-g`, `--genes-ar` | Allelome.PRO2 locus table of the genes (RNA-seq) | *required* |
| `-p`, `--peaks-ar` | Allelome.PRO2 locus table of the peaks (H3K27ac ChIP-seq) | *required* |
| `-a`, `--approach` | `a1_mp`, `a1_abs`, `a2_mp` or `a2_abs` | *required* |
| `-o`, `--output` | output file name **without extension**, saved as tab-separated `.txt` | *required* |
| `--gabc-cutoff` | minimal gABC score of an enhancer–gene interaction | `0.02` |
| `--maternal-cutoff` | enhancer is maternal if AR ≥ value (approach 2 only) | `0.7` |
| `--paternal-cutoff` | enhancer is paternal if AR ≤ value (approach 2 only) | `0.3` |

The cut-offs must satisfy `0 ≤ paternal-cutoff < maternal-cutoff ≤ 1`.

### 3.2 Processing steps

1. Reading the four input files
2. Adding the number of enhancers per gene from the GeneInfo file (`nEnhancer_STARE`)
3. Adding `AR_gene` (via Ensembl ID) and `AR_peak` (via peak position) to every interaction
4. Filtering: only interactions with gABC ≥ `--gabc-cutoff` and genes with an AR value are kept
5. Calculating the selected approach
6. Writing the result to `<output>.txt`

---

## 4. Approaches

| Name | Approach | Version | Level | Uses AR cut-offs |
|---|---|---|---|---|
| `a1_mp` | Allelic Enhancer Activity Distance | maternal/paternal | interaction | no |
| `a1_abs` | Allelic Enhancer Activity Distance | absolute | interaction + gene | no |
| `a2_mp` | Allelic Enhancer Counts per Gene | maternal/paternal | gene | yes |
| `a2_abs` | Allelic Enhancer Counts per Gene | absolute | gene | yes |

**Notation:** $r$ = enhancer, $g$ = gene, $R_g$ = all enhancers of gene $g$ after the gABC cut-off,
$AR_r$ = allelic ratio of enhancer $r$.

### 4.1 Approach 1: Allelic Enhancer Activity Distance

The gABC score of every interaction is split between the alleles according to the AR of the enhancer:

$$gABC_{r,g,m} = AR_r \cdot gABC_{r,g} \qquad gABC_{r,g,p} = (1 - AR_r) \cdot gABC_{r,g}$$

Using only these two values is not sufficient: a biallelic enhancer (AR = 0.5) gives low values for both
alleles, which cannot be distinguished from the non-dominant allele of an allele-specific enhancer.
Therefore the difference between both alleles is used:

$$\Delta^1_{r,g} = gABC_{r,g,m} - gABC_{r,g,p} = gABC_{r,g} \cdot (2 \cdot AR_r - 1)$$

The factor $(2 \cdot AR_r - 1)$ is +1 for a completely maternal, 0 for a biallelic and −1 for a completely
paternal enhancer.

![Example Approach 1](docs/example_approach1.png)

*Example: gene G1 is regulated by a maternal (E1), a biallelic (E2) and a paternal (E3) enhancer. The biallelic
enhancer gets |Δ| = 0, the allele-specific enhancers get higher values.*

**Absolute version (`a1_abs`).** Because the gABC cut-off removes interactions, the remaining scores of a gene
no longer sum up to 1. They are therefore scaled per gene before calculating the difference:

$$gABC^{scaled}_{r,g} = \frac{gABC_{r,g}}{\sum_{i \in R_g} gABC_{i,g}}$$

$$|\Delta^1_{r,g}| = \left| gABC^{scaled}_{r,g} \cdot (2 \cdot AR_r - 1) \right| \qquad |\Delta^1_g| = \sum_{r \in R_g} |\Delta^1_{r,g}|$$

### 4.2 Approach 2: Allelic Enhancer Counts per Gene

Approach 2 gives the number of allele-specific enhancers more influence than the gABC score.
For every gene, the maternal ($R^m_g$: AR ≥ 0.7), paternal ($R^p_g$: AR ≤ 0.3) and allele-specific
($R^a_g = R^m_g \cup R^p_g$) enhancers are counted ($n^m_g$, $n^p_g$, $n^a_g$), and their scaled gABC scores are summed up:

$$S^x_g = \sum_{r \in R^x_g} gABC^{scaled}_{r,g} \qquad x \in \{m, p, a\}$$

**Maternal/paternal version (`a2_mp`)**

$$M_g = n^m_g \cdot S^m_g \qquad P_g = n^p_g \cdot S^p_g \qquad \Delta^2_g = M_g - P_g$$

$\Delta^2_g > 0$: maternal, $\Delta^2_g < 0$: paternal, $\Delta^2_g = 0$: biallelic.

![Example Approach 2](docs/example_approach2.png)

*Example: gene G1 has two maternal and two paternal enhancers, but the paternal enhancers have a much lower
gABC score. Weighting the counts with the summed gABC scores classifies G1 as maternally regulated.*

**Absolute version (`a2_abs`)**

$$A_g = n^a_g \cdot S^a_g$$

---

## 5. Output

The output is a tab-separated `.txt` file with one row per enhancer–gene interaction. It contains all columns
of the filtered STARE file plus the following columns. Gene-level values are repeated for every enhancer of the gene.

**Added for all approaches**

| Column | Description |
|---|---|
| `nEnhancer_STARE` | number of enhancers of the gene from the STARE GeneInfo file (before the gABC cut-off of this tool) |
| `gene_id` | Ensembl ID without version |
| `AR_gene` | allelic ratio of the gene (RNA-seq) |
| `peak_name` | name of the peak in the Allelome.PRO2 table |
| `AR_peak` | allelic ratio of the enhancer peak (H3K27ac ChIP-seq) |

**Approach 1**

| Column | Symbol | Version | Description |
|---|---|---|---|
| `gmABC` | $gABC_{r,g,m}$ | both | maternal gABC score |
| `gpABC` | $gABC_{r,g,p}$ | both | paternal gABC score |
| `delta` | $\Delta^1_{r,g}$ | `a1_mp` | difference of maternal and paternal gABC score |
| `gene_sum(ABC)` | $\sum_{i \in R_g} gABC_{i,g}$ | `a1_abs` | sum of gABC scores of the gene |
| `ABC_scaled` | $gABC^{scaled}_{r,g}$ | `a1_abs` | gABC score scaled per gene |
| `\|delta\|` | $\|\Delta^1_{r,g}\|$ | `a1_abs` | absolute scaled difference per interaction |
| `sum(\|delta\|)_perGene` | $\|\Delta^1_g\|$ | `a1_abs` | sum of \|delta\| per gene |

**Approach 2**

| Column | Symbol | Version | Description |
|---|---|---|---|
| `nEnhancer` | $\|R_g\|$ | both | number of enhancers of the gene after the gABC cut-off |
| `gene_sum(ABC)` | $\sum_{i \in R_g} gABC_{i,g}$ | both | sum of gABC scores of the gene |
| `ABC_scaled` | $gABC^{scaled}_{r,g}$ | both | gABC score scaled per gene |
| `nEnhancer_m` / `nEnhancer_p` | $n^m_g$ / $n^p_g$ | `a2_mp` | number of maternal / paternal enhancers |
| `sum(gABC)m` / `sum(gABC)p` | $S^m_g$ / $S^p_g$ | `a2_mp` | summed scaled gABC of maternal / paternal enhancers |
| `maternal_value` / `paternal_value` | $M_g$ / $P_g$ | `a2_mp` | maternal / paternal gene score |
| `dist_m_p` | $\Delta^2_g$ | `a2_mp` | difference of maternal and paternal score |
| `prediction_value` | | `a2_mp` | +1 maternal, −1 paternal, 0 biallelic (sign of $\Delta^2_g$) |
| `nEnhancer_a` | $n^a_g$ | `a2_abs` | number of allele-specific enhancers |
| `sum(gABC)a` | $S^a_g$ | `a2_abs` | summed scaled gABC of allele-specific enhancers |
| `as_value` | $A_g$ | `a2_abs` | allele-specific gene score |

---

## 6. Recommended cut-offs for classification

asinteractions calculates the scores but does not apply a final classification cut-off (except the sign in
`prediction_value`). In the thesis, the following gene-level cut-offs were chosen with precision–recall
analyses against the gene AR from Allelome.PRO2 (mouse heart, F1 C57BL/6J × CAST/EiJ):

| Approach | Column | Maternal / allele-specific | Paternal |
|---|---|---|---|
| `a1_mp` | `delta` summed per gene | ≥ 0.2 | ≤ −0.1 |
| `a1_abs` | `sum(\|delta\|)_perGene` | ≥ 0.2 | – |
| `a2_mp` | `dist_m_p` | ≥ 0.1 | ≤ −0.1 |
| `a2_abs` | `as_value` | ≥ 0.1 | – |

The asymmetric cut-offs of `a1_mp` compensate the maternal shift of the AR values in this dataset.
The cut-offs were optimized on the evaluation data and should be adapted for other datasets.

**Which approach to use?**
- **Approach 1** to find as many allele-specifically regulated genes as possible; it also uses enhancers close
  to the AR thresholds (higher recall).
- **Approach 2** for more precise predictions based on enhancers with a clearly allele-specific AR (higher precision).
- **Absolute versions** if repressive interactions are also of interest, **maternal/paternal versions** if the
  direction of the regulation is needed.

---

## 7. Limitations

- **Missing enhancer AR values:** an AR value can only be calculated for peaks that overlap an informative SNP
  and have enough reads. In the thesis, only about 50 % of the H3K27ac peaks had an AR value. Enhancers without
  an AR value are treated like biallelic enhancers and pull the gene score towards zero.
- **Rescaling:** the gABC scores are rescaled to a sum of 1 per gene after the cut-off. For genes that lose a
  large share of their gABC score, the remaining enhancers get much more weight.
- **Reference mapping bias:** if allele 1 is also the reference genome allele, AR values are shifted towards
  allele 1. In the thesis data, the AR distributions had their maximum at about 0.55 instead of 0.5.
- **No ground truth:** no reference for allele-specific enhancer–gene regulation exists. The gene AR measures
  allele-specific expression, which can also have other causes (promoter variants, imprinting, splicing).

---

## 8. Repository structure

```
asinteractions/
├── as_scoring.py                             # entry point: reads the flags and runs the pipeline
├── merge_filter_files.py                     # reading, merging GeneInfo and AR information, filtering
├── approach1_maternal_paternal_version.py    # a1_mp
├── approach1_absolute_version.py             # a1_abs
├── approach2_maternal_paternal_version.py    # a2_mp
├── approach2_absolute_version.py             # a2_abs
├── docs/                                     # figures for the README
├── requirements.txt
└── README.md
```

---

## 9. References

- **STARE / gABC score:** Hecker, D. et al. (2023). The adapted Activity-By-Contact model for enhancer–gene
  assignment and its application to single-cell data. *Bioinformatics* 39, btad062.
  https://doi.org/10.1093/bioinformatics/btad062
- **Allelome.PRO2 / Allelome.LINK:** Hasenbein, T.P. et al. (2025). Allele-specific genomics decodes gene targets
  and mechanisms of the non-coding genome. *Nucleic Acids Res.* 53, gkaf912. https://doi.org/10.1093/nar/gkaf912
- **ABC model:** Fulco, C.P. et al. (2019). Activity-by-contact model of enhancer–promoter regulation from
  thousands of CRISPR perturbations. *Nat. Genet.* 51, 1664–1669. https://doi.org/10.1038/s41588-019-0538-0

### Data used in the thesis
- RNA-seq: GEO [GSE269513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269513), heart, 9-week-old female F1 hybrid mice (C57BL/6J × CAST/EiJ)
- H3K27ac ChIP-seq: ENCODE experiment [ENCSR349EHZ](https://www.encodeproject.org/experiments/ENCSR349EHZ/) (peaks ENCFF533QYU, alignments ENCFF344LBG, ENCFF530JVC)
- Reference genome mm10, annotation GENCODE vM25

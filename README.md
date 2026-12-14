# asinteractions

**Allele-specific modification of the gABC score for enhancer–gene interactions**

This repository contains the code of the bachelor thesis
*"Enabling allele-specific analysis of epigenome data"* 

[STARE](https://github.com/SchulzLab/STARE) predicts enhancer–gene interactions with the generalized
Activity-by-Contact (gABC) score, but it does not consider on which allele an enhancer is active.
asinteractions adds this information: it combines the gABC scores from STARE with the allelic ratios (AR)
of genes and enhancer peaks from [Allelome.PRO2](https://github.com/AndergassenLab/Allelome.LINK/) and calculates
allele-specific scores with two approaches:

- **Approach 1 – Allelic Enhancer Activity Distance:** splits the gABC score of every interaction between
  the two alleles according to the AR of the enhancer and uses the difference between both alleles.
- **Approach 2 – Allelic Enhancer Counts per Gene:** counts the allele-specific enhancers of a gene and
  weights this count by their summed gABC scores.

Each approach exists in a **maternal/paternal** version and an **absolute** version

---

## 1. Installation

```bash
git clone https://github.com/pakunz1/asinteractions.git
cd asinteractions
```

**Requirements:** Python ≥ 3.8, [numpy], [pandas]

---

## 2. Input

### 2.1 Workflow

![Workflow](docs/workflow.png)

*Merging, filtering and allele-specific modification of the STARE output. The STARE interactions are extended
with the number of enhancers per gene (from the GeneInfo file), the gene AR (via the Ensembl ID) and the peak AR (via the peak position). Interactions with gABC < 0.02 and
genes without an AR value are removed. The result is then used to calculate the chosen approaches.*


### 2.2 Input files

| Tool | Input data | Output used here |
|---|---|---|
| **STARE** | H3K27ac peak file, gene annotation (GTF) | `*_scoredInteractions.txt`, `*_GeneInfo.txt` |
| **Allelome.PRO2** | RNA-seq BAM + gene annotation (BED) + phased SNP file (BED) | `locus_table.txt` (genes) |
| **Allelome.PRO2** | H3K27ac ChIP-seq BAM + peak file (BED6) + phased SNP file (BED) | `locus_table.txt` (peaks) |

### 2.3 Required columns

| Flag | File | Required columns |
|---|---|---|
| `--stare` | STARE scored interactions | `Ensembl ID`, `PeakID`, `ABC-Score` |
| `--geneinfo` | STARE GeneInfo | `Ensembl ID`, `#ENHANCER` |
| `--genes-ar` | Allelome.PRO2 locus table of RNA-seq| `name`, `allelic_ratio` |
| `--peaks-ar` | Allelome.PRO2 locus table of ChIP-seq | `chr`, `start`, `end`, `name`, `allelic_ratio` |

**Matching of the files**
- **GeneInfo:** the number of enhancers per gene (`#ENHANCER`) is matched to the STARE file via the full `Ensembl ID`.
- **Genes:** the version suffix of `Ensembl ID` is removed  and matched to `name` of the gene locus table.
- **Peaks:** `PeakID` in the STARE file has the format `chr:start-end`. For the peak locus table, this ID is built from `chr`, `start` and `end`.

---

## 3. Usage

```bash
python as_scoring.py \
    --stare    scoredInteractions.txt \
    --geneinfo GeneInfo.txt \
    --genes-ar rna_locus_table.txt \
    --peaks-ar peak_locus_table.txt \
    --approach selected_approach \
    --output   output folder \
    --gabc-cutoff x \
    --maternal-cutoff x \
    --paternal-cutoff x
```

`python as_scoring.py --help` lists all options.

### 3.1 Flags

| Flag | Description | Default |
|---|---|---|
| `-s`, `--stare` | STARE scored_interactions.txt file | *required* |
| `-i`, `--geneinfo` | STARE GeneInfo.txt file | *required* |
| `-g`, `--genes-ar` | Allelome.PRO2 locus_table.txt of the genes (RNA-seq) | *required* |
| `-p`, `--peaks-ar` | Allelome.PRO2 locus_table.txt of the peaks (H3K27ac ChIP-seq) | *required* |
| `-a`, `--approach` | `a1_mp`, `a1_abs`, `a2_mp` or `a2_abs` | *required* |
| `-o`, `--output` | output directory and file name, saved as tab-separated `.txt` | *required* |
| `--gabc-cutoff` | cut-off for gABC score of enhancer–gene interactions | `0.02` |
| `--maternal-cutoff` | enhancer is maternal if AR ≥ value  | `0.7` |
| `--paternal-cutoff` | enhancer is paternal if AR ≤ value  | `0.3` |

The cut-offs must satisfy `0 ≤ paternal-cutoff < maternal-cutoff ≤ 1` and `gabc-cutoff ≤ 0`

---

## 4. Approaches

| Name | Approach | Version | 
|---|---|---|---|---|
| `a1_mp` | Allelic Enhancer Activity Distance | maternal/paternal version | 
| `a1_abs` | Allelic Enhancer Activity Distance | absolute version | 
| `a2_mp` | Allelic Enhancer Counts per Gene | maternal/paternal version |
| `a2_abs` | Allelic Enhancer Counts per Gene | absolute version | 

**Notation:** $r$ = enhancer, $g$ = gene, $R_g$ = all enhancers of gene $g$ after the gABC cut-off,
$AR_r$ = allelic ratio of enhancer $r$.

---

## 5. Output

The output is a tab-separated `.txt` file with one row per enhancer–gene interaction. It contains all columns
of the filtered STARE file plus the following columns. Gene-level values are repeated for every enhancer of the gene.

**Added for all approaches**

| Column | Description |
|---|---|
| `nEnhancer_STARE` | number of enhancers of the gene from the STARE GeneInfo file  |
| `gene_id` | Ensembl ID without version |
| `AR_gene` | allelic ratio of the gene (RNA-seq) |
| `peak_name` | name of the peak in the Allelome.PRO2 table |
| `AR_peak` | allelic ratio of the enhancer peak (H3K27ac ChIP-seq) |

**Approach 1 maternal/paternal specific version**

| Column | Symbol | Description |
|---|---|---|---|
| `gmABC` | $gABC_{r,g,m}$ | maternal gABC score |
| `gpABC` | $gABC_{r,g,p}$ | paternal gABC score |
| `delta` | $\Delta^1_{r,g}$ | difference of maternal and paternal gABC score |

**Approach 1 absolute version**

| Column | Symbol | Description |
|---|---|---|---|
| `gmABC` | $gABC_{r,g,m}$ | maternal gABC score |
| `gpABC` | $gABC_{r,g,p}$ | paternal gABC score |
| `delta` | $\Delta^1_{r,g}$ | difference of maternal and paternal gABC score |
| `gene_sum(ABC)` | $\sum_{i \in R_g} gABC_{i,g}$ | `a1_abs` | sum of gABC scores of the gene |
| `ABC_scaled` | $gABC^{scaled}_{r,g}$  | gABC score scaled per gene |
| `\|delta\|` | $\|\Delta^1_{r,g}\|$ |  absolute scaled difference per interaction |
| `sum(\|delta\|)_perGene` | $\|\Delta^1_g\|$ | sum of \|delta\| per gene |

**Approach 2 maternal/paternal specific version**

| Column | Symbol | Description |
|---|---|---|---|
| `nEnhancer` | $\|R_g\|$ | number of enhancers of the gene after the gABC cut-off |
| `gene_sum(ABC)` | $\sum_{i \in R_g} gABC_{i,g}$ | sum of gABC scores of the gene |
| `ABC_scaled` | $gABC^{scaled}_{r,g}$ | gABC score scaled per gene |
| `nEnhancer_m` / `nEnhancer_p` | $n^m_g$ / $n^p_g$ |  number of maternal / paternal enhancers |
| `sum(gABC)m` / `sum(gABC)p` | $S^m_g$ / $S^p_g$ | summed scaled gABC of maternal / paternal enhancers |
| `maternal_value` / `paternal_value` | $M_g$ / $P_g$ | maternal / paternal gene score |
| `dist_m_p` | $\Delta^2_g$ | difference of maternal and paternal score |
| `prediction_value` |  +1 maternal, −1 paternal, 0 biallelic (sign of $\Delta^2_g$) |

**Approach 2 absolute version**

| Column | Symbol | Version | Description |
|---|---|---|---|
| `nEnhancer` | $\|R_g\|$ | both | number of enhancers of the gene after the gABC cut-off |
| `gene_sum(ABC)` | $\sum_{i \in R_g} gABC_{i,g}$ | both | sum of gABC scores of the gene |
| `ABC_scaled` | $gABC^{scaled}_{r,g}$ | both | gABC score scaled per gene |
| `nEnhancer_a` | $n^a_g$ | `a2_abs` | number of allele-specific enhancers |
| `sum(gABC)a` | $S^a_g$ | `a2_abs` | summed scaled gABC of allele-specific enhancers |
| `as_value` | $A_g$ | `a2_abs` | allele-specific gene score |

---

## 6. Recommended cut-offs for classification

asinteractions calculates the scores but does not apply a final classification cut-off. In the thesis, the following gene-level cut-offs were chosen with precision–recall
analyses against the gene AR from Allelome.PRO2:

| Approach | Column | Maternal  | Paternal | allele-specific |
|---|---|---|---|
| `a1_mp` | `delta` summed per gene | ≥ 0.2 | ≤ −0.1 | – |
| `a1_abs` | `sum(\|delta\|)_perGene` | - | – | ≥ 0.2 |
| `a2_mp` | `dist_m_p` | ≥ 0.1 | ≤ −0.1 | – |
| `a2_abs` | `as_value` | - | – | ≥ 0.1 |

The asymmetric cut-offs of `a1_mp` compensate the maternal bias of the AR values in this dataset.
The cut-offs were optimized on the evaluation data and should be adapted for other datasets.

---


## 9. References

- **STARE / gABC score:** Hecker, D. et al. (2023). The adapted Activity-By-Contact model for enhancer–gene
  assignment and its application to single-cell data. *Bioinformatics* 39, btad062.
  https://doi.org/10.1093/bioinformatics/btad062
- **Allelome.PRO2 / Allelome.LINK:** Hasenbein, T.P. et al. (2025). Allele-specific genomics decodes gene targets
  and mechanisms of the non-coding genome. *Nucleic Acids Res.* 53, gkaf912. https://doi.org/10.1093/nar/gkaf912

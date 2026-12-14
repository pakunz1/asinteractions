# asinteractions
This repository contains the code of the bachelor thesis "Enabling allele-specific analysis of epigenome data".

This repository requires the output files of STARE and Allelome.PRO2 and uses the AR (allelic ratio) information as well as the predicted gene-enhancer interactions by STARE to calculate different approaches of allele-specific modified gABC scores.

1. Installation
The source code is provided as GitHub repository. It needs to be download and unzipped and then be runned via the terminal.
git clone https://github.com/pakunz1/asinteractions.git
cd asinteractions
1.1 Dependencies
numpy and panda
1.2 Content of the repository
The github repository contains the following files:
README.md Markdown file with the description of asinteractions
as_scoring einstieg in repository reading flags
merge_filter_flies.py merging STARE output with Allelome.PRO2 output and applying gABC cut off as well as only keeping rows with genes having AR values
approach_1_absolute_version.py "Allelic Enhancer Activity Distance" Approach the absolute version
approach_1_maternal_paternal_version.py "Allelic Enhancer Activity Distance" Approach the maternal/paternal specific version
approach_2_absolute_version.py "Allelic Enhancer Counts per Gene " Approach the absolute version
approach_2_maternal_paternal_version.py "Allelic Enhancer Counts per Gene" Approach the maternal/paternal specific version

3. Run Repository
To run asinteractions, the input files as described below are required.(2.1) The script can be runned by the following command in the terminal:
python as_scoring.py \
    --stare    stare_file \
    --genes-ar gene_ar_file \
    --peaks-ar peak_ar_file \
    --approach version \
    --output   output_name \
    --gabc-cutoff value \
    --maternal-cutoff value \
    --paternal-cutoff value
 python run.py --help lists all options.  

2.1 Input files
Four different files are required as an input:
- Output of STARE for RNA-seq and ChIP-seq : scored_interactions.txt
- Output of STARE for RNA-seq and ChIP-seq  : GeneInfo.txt
- Output of Allelome.PRO2 for RNA-seq : locus_table.txt
- Output of Allelome.PRO2 for ChIP-seq : locus_table.txt
The STARE scored_interactions file needs the columns:
The STARE GeneInfo file needs the columns:
The Allelome.PRO2 RNA-seq file needs the columns :
The Allelome.PRO2 for ChIP-seq file needs the columns :
2.2 Input flags:
  Flag	Meaning	Default
-s, --stare	STARE scored interactions file	required
-g, --genes-ar	Allelome.PRO2 locus table of the genes (RNA-seq)	required
-p, --peaks-ar	Allelome.PRO2 locus table of the peaks (H3K27ac ChIP-seq)	required
-a, --approach	a1_mp, a1_abs, a2_mp, a2_abs	required
-o, --output	output file (tab-separated)	required
--gabc-cutoff	minimal ABC-Score of an interaction	0.02
--maternal-cutoff	AR_peak ≥ value → maternal enhancer (approach 2)	0.7
--paternal-cutoff	AR_peak ≤ value → paternal enhancer (approach 2)	0.3
2.3 Approach Selection:
  Name	File	Description
a1_mp	approach1_maternal_paternal_version.py	gmABC = ABC·AR, gpABC = ABC·(1−AR), delta = gmABC − gpABC
a1_abs	approach1_absolute_version.py	same with the ABC-Score scaled per gene, |delta| and sum(|delta|) per gene
a2_mp	approach2_maternal_paternal_version.py	counts and scaled ABC sums of maternal/paternal enhancers per gene, prediction +1 / 0 / −1
a2_abs	approach2_absolute_version.py	counts and scaled ABC sums of allele-specific enhancers per gene (as_value)
2.3 Output files
  <img width="454" height="139" alt="image" src="https://github.com/user-attachments/assets/21b441ee-9eee-416f-9fcd-70b5b44908c4" />
  <img width="407" height="351" alt="image" src="https://github.com/user-attachments/assets/2b0ab4ab-409a-450a-8b7c-8a9452733a1f" />


# High-throughput Generation of Structure-based Protein Phylogenies

This repository contains all scripts, YAML files containing the environment requirements and the JCVI-syn3.0 proteome dataset for MSc Bioinformatics dissertation project: **"High-throughput Generation of Structure-based Protein Phylogenies"** at the University of Edinburgh. Due to the large size of the complete outputs, this repository contains only representative examples. 

This project aimed to develop an automated method for high-throughput generation of phylogenetic trees from a distance matrix assembled using values from structural protein alignments that can be run on High Performance Computing (HPC) Cluster. The scripts contain anonymised s numbers in file paths. They have to be replaced with the existing user's s number for the workflow to run on Eddie HPC cluster.


---

## Repository Structure
```
High-throughput_structure-based_protein_phylogenies/
│
├── data_JCVI_proteome/ # JCVI-syn3A proteome files in PDB format [1]
│
├── FATCATvsFoldSeek_alignment/ # example outputs of FATCAT (global) and FoldSeek (local) alignment of the same protein pair
│
├── ribosomal_subunits_distances/ # analysis of 50S & 30S ribosomal subunits relationships in the structure-based phylogenetic tree
│
├── sequence_based_phylogenetic_tree/ # scripts for assembly of sequence-based NJ tree using Needleman–Wunsch and comparison using the Robinson–Foulds (RF) distance
│
├── structure_based_phylogenetic_tree/ # main structure-based phylogenetic tree pipeline (Snakemake + HPC scripts)
│ ├── scripts/ # scripts called by Snakemake
│ ├── parallel_scrips/ # HPC array jobs for pairwise FATCAT
│ ├── Snakefile # Snakemake workflow 
│ └── config_anonymised.yaml # config file 
│
├── envs/ # conda environment YAML files 
│
└── tree_analysis/ # tree benchmarking with CATH [2] annotations
```

## References
1. 1. Bianchi, D.M., et al., Toward the Complete Functional Characterization of a Minimal Bacterial Proteome. J Phys Chem B, 2022. 126(36): p. 6820-6834.
2. 2. Sillitoe, I., et al., CATH: increased structural coverage of functional space. Nucleic Acids Res, 2021. 49(D1): p. D266-D273.

#!/usr/bin/env bash

# Download proteomes from NCBI
python scripts/download_proteomes.py $1 data/proteomes/       

# Map proteome ids and merge                             
python scripts/map_merge_proteomes.py \
    -i data/proteomes \
    -o processed_data/all_proteomes.fasta    

# Cluster proteomes                   
python scripts/cluster_proteomes_mmseqs.py \
    -i processed_data/all_proteomes.fasta \
    -o processed_data/clustering_output    

# Select orthological gene families (clusters that have one gen of each genome)  TODO choose higher number of clusters
python scripts/generate_gene_families.py \
    -i processed_data/all_proteomes.fasta \
    -o processed_data/gene_families \
    -c processed_data/clustering_output/clusters.tsv

# Align genes within families
python scripts/align_genes.py -i processed_data/gene_families/ -o processed_data/gene_families_aligned -w 4

# Compute family gene trees with NJ mehtod
python scripts/compute_gene_trees.py -i processed_data/gene_families_aligned/ -o processed_data/gene_family_trees -t NJ -w 4

# Concat all trees into 1 file
cat processed_data/gene_family_trees/*.nwk > processed_data/gene_trees.tre

# Compute consensus tree
mkdir results
Rscript scripts/compute_and_analyze_consensus_tree.r

# Compute supertree
java -jar Astral/astral.5.7.8.jar -i processed_data/gene_trees.tre -o results/supertree.tre
Rscript scripts/analyze_supertree.r

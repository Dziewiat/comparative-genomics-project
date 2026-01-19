# For replication
GitHub repository link: https://github.com/Dziewiat/comparative-genomics-project

# Requirements
To use this pipeline you have to install the following command line tools:
- `mmseqs` (gene clustering)
- `MAFFT` (sequence alignment)
- `MEGA CC` (phylogenetic tree computation)

Also, you need to install following `R` packages:
- `ape`
- `TreeDist`
- `TreeTools`

And `python` packages listed in the `requirements.txt` file.

Additionally, you should download the `Astral` tool into this directory (supertree computation). 

# Pipeline
The whole phylogenetic pipeline takes only a text file containing species names separated by newline. It downloads the specified proteomes and performs a full phylogenetic analysis, returning inferred consensus trees and supertrees, comparing them to literature (`42_complete_fungal_genomes_phylogeny.pdf` -> `data/mrp_paper_supertree.nwk`) and phylogeny tree generated from `timetree.org` (`data/timetree_tree.nwk`).

### Usage
To run the pipeline just run:
```bash
./whole_pipeline.sh data/species_names.txt 
```
It should take ~10 minutes.

# Scripts
You can also call single parts of the pipeline in a form of preprocessing scripts. Below there are short descriptions of usage for each script.

### Download proteomes
```bash
python download_proteomes.py species.txt output_dir/
```

### Map and merge proteomes
Maps gene ids to their genome names for further analysis and merges all proteomes into one fasta file.
```bash
usage: map_merge_proteomes.py [-h] -i INPUT -o OUTPUT

Map seq ids to their filenames and merge multiple fasta files.

options:
  -h, --help            show this help message and exit
  -i INPUT, --input INPUT
                        A directory containing the fasta files.
  -o OUTPUT, --output OUTPUT
                        Output merged file.
```

### Cluster genes 
Cluster genes from proteomes into probable families.
```bash
usage: cluster_proteomes_mmseqs.py [-h] -i INPUT -o OUTPUT [--min-seq-id MIN_SEQ_ID] [-c COVERAGE] [--threads THREADS]

Cluster multiple fungal proteomes using MMseqs2

options:
  -h, --help            show this help message and exit
  -i INPUT, --input INPUT
                        Merged proteome FASTA file
  -o OUTPUT, --output OUTPUT
                        Output directory
  --min-seq-id MIN_SEQ_ID
                        Minimum sequence identity (default: 0.5)
  -c COVERAGE, --coverage COVERAGE
                        Alignment coverage threshold (default: 0.8)
  --threads THREADS     Number of CPU threads
```

### Filter orthologous gene families
From clustering results, choose only clusters containing one gene per genome (cluster of orthologs).
```bash
usage: generate_gene_families.py [-h] -i INPUT_FILEPATH -o OUTDIR -c CLUSTER_TSV [-n N_GENOMES]

Cluster multiple fungal proteomes using MMseqs2.

options:
  -h, --help            show this help message and exit
  -i INPUT_FILEPATH, --input_filepath INPUT_FILEPATH
                        Merged and mapped proteome FASTA file.
  -o OUTDIR, --outdir OUTDIR
                        Output directory for chosen cluster files.
  -c CLUSTER_TSV, --cluster_tsv CLUSTER_TSV
                        Clustering tsv output.
  -n N_GENOMES, --n_genomes N_GENOMES
                        Number of genomes (optional).
```

### Gene family Multi-Sequence Alignment
```bash
usage: align_genes.py [-h] [-i INPUT_DIR] [-o OUTPUT_DIR] [-w NUM_WORKERS]

options:
  -h, --help            show this help message and exit
  -i INPUT_DIR, --input_dir INPUT_DIR
                    Directory containing .fasta files to be aligned.
  -o OUTPUT_DIR, --output_dir OUTPUT_DIR
                    Directory to save the aligned fasta files.
  -w NUM_WORKERS, --num_workers NUM_WORKERS
                    Number of parallel threads for processing.
```

### Gene trees computation
```bash
usage: compute_gene_trees.py [-h] [-i INPUT_DIR] [-o OUTPUT_DIR] [-t {NJ,ML,MP}] [-w NUM_WORKERS]

options:
  -h, --help            show this help message and exit
  -i INPUT_DIR, --input_dir INPUT_DIR
                    Directory containing aligned .fasta files.
  -o OUTPUT_DIR, --output_dir OUTPUT_DIR
                    Directory to save the computed trees.
  -t {NJ,ML,MP}, --tree_type {NJ,ML,MP}
  -w NUM_WORKERS, --num_workers NUM_WORKERS
```

### Consensus tree computation
```bash
mkdir results
Rscript scripts/compute_and_analyze_consensus_tree.r
```

### Supertree computation
```bash
mkdir results
java -jar Astral/astral.5.7.8.jar -i processed_data/gene_trees.tre -o results/supertree.tre
Rscript scripts/analyze_supertree.r
```



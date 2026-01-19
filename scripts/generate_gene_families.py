import os
import shutil
import argparse
import pandas as pd

from Bio import SeqIO


def filter_orthological_clusters(cluster_tsv, n_genomes=None) -> pd.DataFrame:
    """Return dataframe of genes belogning to othological clusters (having one gene from each organism) from .tsv clustering results."""
    clusters_df = pd.read_csv(cluster_tsv, sep="\t", header=None)
    clusters_df.columns = ["cluster_name", "gene_id"]
    clusters_df[["species_name","seq_id"]] = clusters_df.gene_id.str.split('|', expand=True)
    
    if not n_genomes:
        n_genomes = len(clusters_df.species_name.unique())
    
    # Count total proteins per cluster
    cluster_size = clusters_df.groupby("cluster_name").size()

    # Count unique species per cluster
    unique_species = clusters_df.groupby("cluster_name")["species_name"].nunique()

    # Keep clusters where size == unique species
    single_copy_clusters = cluster_size[(cluster_size == n_genomes) & (unique_species == n_genomes)].index

    # Subset the original dataframe
    df_single_copy = clusters_df[clusters_df["cluster_name"].isin(single_copy_clusters)]

    return df_single_copy


def collect_orthological_sequences(orthological_gene_ids, input_filepath):
    """Collect and store orthological gene ids and sequences."""
    ort_seq = {}
    with open(input_filepath, "r") as f:
        for record in SeqIO.parse(f, "fasta"):
            if str(record.id) in orthological_gene_ids:
                ort_seq[str(record.id)] = str(record.seq)

    return ort_seq


def save_fasta_from_df(df: pd.DataFrame, output_file: str):
    """Save fasta file from a cluster df."""
    with open(output_file, "w") as f:
        for i, row in df.iterrows():
            f.write(f">{row.species_name}\n")   # [{row.seq_id}]\n")
            f.write(f"{row.sequence}\n")


def main(input_filepath, outdir, cluster_tsv, n_genomes):
    """Find orthological clusters and save each to a separate fasta file."""
    shutil.rmtree(outdir, ignore_errors=True)
    os.makedirs(outdir, exist_ok=True)

    df_single_copy = filter_orthological_clusters(cluster_tsv, n_genomes)
    
    orthological_gene_ids = set(df_single_copy.gene_id)
    orthological_sequences = collect_orthological_sequences(orthological_gene_ids, input_filepath)
    
    df_single_copy["sequence"] = df_single_copy.gene_id.map(orthological_sequences)

    cluster_dfs = dict(tuple(df_single_copy.groupby("cluster_name")))

    for i, (cluster_name, df) in enumerate(cluster_dfs.items()):
        output_filepath = os.path.join(outdir, f"C{i}.fasta")
        save_fasta_from_df(df, output_filepath)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Cluster multiple fungal proteomes using MMseqs2.")
    parser.add_argument("-i", "--input_filepath", required=True, help="Merged and mapped proteome FASTA file.")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory for chosen cluster files.")
    parser.add_argument("-c", "--cluster_tsv", required=True, help="Clustering tsv output.")
    parser.add_argument("-n", "--n_genomes", type=int, default=None, help="Number of genomes (optional).")

    args = parser.parse_args()

    main(**vars(args))


# NOTE MSA find the most similar sequence to the others and eliminate the others


import os 
import argparse
import subprocess
import shutil

from pathlib import Path
from Bio import SeqIO


def map_fasta_ids(fasta_filepath, outdir):
    "Map a fasta file ids to contain the species name and save the modified file to a temporary directrory."
    species, ext = os.path.splitext(os.path.basename(fasta_filepath))
    tmp_filepath = f"{outdir}/tmp_map/{species}_tmp{ext}"
    with open(fasta_filepath, "r") as src, open(tmp_filepath, "w") as tmp:
        for record in SeqIO.parse(src, "fasta"):
            id_mapped = f"{species}|{record.id}"
            tmp.write(f">{id_mapped}\n")
            tmp.write(f"{record.seq}\n")


def concatenate_fastas(fasta_dir, output_fasta):
    with open(output_fasta, "w") as out:
        for fasta in sorted(Path(fasta_dir).glob("*.fa*")):
            with open(fasta) as f:
                shutil.copyfileobj(f, out)


def main():
    """Map and merge listed fasta files."""
    parser = argparse.ArgumentParser(description="Map seq ids to their filenames and merge multiple fasta files.")
    parser.add_argument("-i", "--input", required=True, help="A directory containing the fasta files.")
    parser.add_argument("-o", "--output", required=True, help="Output merged file.")

    args = parser.parse_args()

    outdir = os.path.dirname(args.output)
    tmp_dir = os.path.join(outdir, "tmp_map")

    shutil.rmtree(tmp_dir, ignore_errors=True)
    os.makedirs(tmp_dir, exist_ok=True)

    # Map and temporarly save fasta files
    for fasta_filename in os.listdir(args.input):
        if ".fa" in fasta_filename:
            fasta_filepath = os.path.join(args.input, fasta_filename)
            map_fasta_ids(fasta_filepath, outdir)

    # Merge fasta files
    concatenate_fastas(tmp_dir, args.output)

    # Delete temp direcotry
    shutil.rmtree(tmp_dir)


if __name__ == "__main__":
    main()


# NOTE exec time ~ 3 sec
#!/usr/bin/env python3

import argparse
import subprocess
import shutil

from pathlib import Path


def run(cmd):
    """Run a shell command and fail loudly if it breaks."""
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main():
    parser = argparse.ArgumentParser(description="Cluster multiple fungal proteomes using MMseqs2")
    parser.add_argument("-i", "--input", required=True, help="Merged proteome FASTA file")
    parser.add_argument("-o", "--output", required=True, help="Output directory")
    parser.add_argument("--min-seq-id", type=float, default=0.5, help="Minimum sequence identity (default: 0.5)")
    parser.add_argument("-c", "--coverage", type=float, default=0.8, help="Alignment coverage threshold (default: 0.8)")
    parser.add_argument("--threads", type=int, default=8, help="Number of CPU threads")

    args = parser.parse_args()

    # Set up and reset directories
    outdir = Path(args.output)
    shutil.rmtree(outdir, ignore_errors=True)
    outdir.mkdir(parents=True)

    tmpdir = outdir / "mmseqs_tmp"
    tmpdir.mkdir(exist_ok=True)

    db = outdir / "proteins_db"
    clu = outdir / "clusters_db"
    tsv = outdir / "clusters.tsv"

    # MMseqs workflow
    run([
        "mmseqs", "createdb",
        str(args.input),
        str(db)
    ])

    run([
        "mmseqs", "cluster",
        str(db),
        str(clu),
        str(tmpdir),
        "--min-seq-id", str(args.min_seq_id),
        "-c", str(args.coverage),
        "--threads", str(args.threads)
    ])

    run([
        "mmseqs", "createtsv",
        str(db),
        str(db),
        str(clu),
        str(tsv)
    ])

    print("\nClustering complete.")
    print(f"Cluster assignments written to: {tsv}")


if __name__ == "__main__":
    main()


# NOTE EXECUTION TIME: 7 min 21 s
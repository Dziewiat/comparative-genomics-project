import os
import subprocess
import argparse
import shutil
from multiprocessing import Pool
from tqdm import tqdm
from pathlib import Path


def compute_tree(tree_args) -> None | str:
    """Run MEGA CC NJ tree computation on a single file."""
    inpath, outdir, tree_type = tree_args
    indir, inname = os.path.split(inpath)
    treename = inname.split("_")[0]  # drop _aligned suffix
    outname = f"{treename}.nwk"
    outpath = os.path.join(outdir, outname)

    try:
        cmd = f"megacc -a mao_sets/infer_{tree_type}_amino_acid.mao -d {inpath} -o {outpath}"
        subprocess.run(
            cmd,
            shell=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL
        )
        return None
    except Exception as e:
        return f"Error processing {inpath}: {e}"


def main(
        input_dir: str,
        output_dir: str,
        tree_type: str,
        num_workers: int,
):
    # Reset output dir to avoid duplication
    shutil.rmtree(output_dir, ignore_errors=True)
    os.makedirs(output_dir)

    # Get list of full paths for files only
    files = [
        os.path.join(input_dir, f)
        for f in os.listdir(input_dir)
        if os.path.isfile(os.path.join(input_dir, f)) and f.endswith(".fasta")
    ]

    tree_args = [(file, output_dir, tree_type) for file in files]

    print(f"Computing {len(files)} {tree_type} trees using {num_workers} workers...")

    with Pool(num_workers) as pool:
        for output in tqdm(pool.imap_unordered(compute_tree, tree_args), desc="Trees computed"):
            if output:
                print(output)

    print(f"Finished! Aligned files saved to {output_dir}")


if __name__ == "__main__":
    # Default variables
    INPUT_DIR = "genes"
    OUTPUT_DIR = "genes_aligned"
    TREE_TYPE = "NJ"
    NUM_WORKERS = os.cpu_count() - 1

    parser = argparse.ArgumentParser()

    parser.add_argument("-i", "--input_dir", type=Path, default=INPUT_DIR)
    parser.add_argument("-o", "--output_dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("-t", "--tree_type", type=str, default=TREE_TYPE, choices=["NJ", "ML", "MP"])
    parser.add_argument("-w", "--num_workers", type=int, default=NUM_WORKERS)

    args = parser.parse_args()

    main(**vars(args))


# NOTE execution time ~1 min
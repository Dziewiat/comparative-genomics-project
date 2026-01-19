import os
import shutil
import subprocess
import argparse
from multiprocessing import Pool
from tqdm import tqdm
from pathlib import Path


def align_file(align_args) -> None | str:
    """Run MAFFT on a single file."""
    inpath, outdir = align_args
    indir, inname = os.path.split(inpath)
    name, ext = os.path.splitext(inname)
    outname = f"{name}_aligned{ext}"
    outpath = os.path.join(outdir, outname)

    try:
        cmd = f"mafft {inpath} > {outpath}"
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
        num_workers: int,
):
    shutil.rmtree(output_dir, ignore_errors=True)
    os.makedirs(output_dir, exist_ok=True)

    # Get list of full paths for files only
    files = [
        os.path.join(input_dir, f)
        for f in os.listdir(input_dir)
        if os.path.isfile(os.path.join(input_dir, f)) and f.endswith(".fasta")
    ]

    align_args = [(file, output_dir) for file in files]

    print(f"Aligning {len(files)} files using {num_workers} workers...")

    with Pool(num_workers) as pool:
        for output in tqdm(pool.imap_unordered(align_file, align_args), desc="Aligned files"):
            if output:
                print(output)

    print(f"Finished! Aligned files saved to {output_dir}")


if __name__ == "__main__":
    # Default variables
    INPUT_DIR = "genes_mapped"
    OUTPUT_DIR = "genes_aligned"
    NUM_WORKERS = os.cpu_count() - 1

    parser = argparse.ArgumentParser()

    parser.add_argument("-i", "--input_dir", type=Path, default=INPUT_DIR)
    parser.add_argument("-o", "--output_dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("-w", "--num_workers", type=int, default=NUM_WORKERS)

    args = parser.parse_args()

    main(**vars(args))


# NOTE execution time ~10 sec

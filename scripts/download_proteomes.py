#!/usr/bin/env python3

import os
import sys
import gzip
import shutil
import requests
from bs4 import BeautifulSoup
from tqdm import tqdm

BASE_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/fungi/"


def read_species(path):
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def species_to_dir(species):
    return species.replace(" ", "_")


def list_directories(url):
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    soup = BeautifulSoup(r.text, "html.parser")
    return [
        a["href"].rstrip("/")
        for a in soup.find_all("a", href=True)
        if a["href"].endswith("/")
        and not a["href"].startswith("../")
    ]


def download_file(url, out_path):
    r = requests.get(url, stream=True, timeout=60)
    r.raise_for_status()
    total = int(r.headers.get("content-length", 0))

    with open(out_path, "wb") as f, tqdm(
        total=total,
        unit="B",
        unit_scale=True,
        desc=os.path.basename(out_path)
    ) as pbar:
        for chunk in r.iter_content(chunk_size=8192):
            if chunk:
                f.write(chunk)
                pbar.update(len(chunk))


def main(species_file, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    not_found = []

    for species in read_species(species_file):
        print(f"\nSearching for {species}")
        species_dir = species_to_dir(species)
        species_url = BASE_URL + species_dir + "/"

        try:
            # Step 1: check species directory
            r = requests.head(species_url, timeout=15)
            if r.status_code != 200:
                raise RuntimeError("Species directory not found")

            # Step 2: latest_assembly_versions
            latest_url = species_url + "latest_assembly_versions/"
            r = requests.head(latest_url, timeout=15)
            if r.status_code != 200:
                raise RuntimeError("latest_assembly_versions not found")

            # Step 3: list assembly directories
            assembly_dirs = list_directories(latest_url)
            if not assembly_dirs:
                raise RuntimeError("No assembly directories found")

            assembly_url = latest_url + assembly_dirs[1] + "/"

            # Step 4: find protein FASTA
            r = requests.get(assembly_url, timeout=30)
            r.raise_for_status()
            soup = BeautifulSoup(r.text, "html.parser")

            protein_files = [
                a["href"]
                for a in soup.find_all("a", href=True)
                if a["href"].endswith("_protein.faa.gz")
            ]

            if not protein_files:
                raise RuntimeError("No protein FASTA found")

            protein_file = protein_files[0]
            protein_url = assembly_url + protein_file

            # Step 5: download & unpack
            gz_path = os.path.join(out_dir, protein_file)
            out_faa = os.path.join(
                out_dir, species.replace(" ", "_") + ".faa"
            )

            print(f"Downloading {protein_file}")
            download_file(protein_url, gz_path)

            print("Unpacking")
            with gzip.open(gz_path, "rb") as f_in, open(out_faa, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)

            os.remove(gz_path)
            print(f"Saved to {out_faa}")

        except Exception as e:
            print(f"Failed: {e}")
            not_found.append(species)

    if not_found:
        with open(os.path.join(out_dir, "not_found.txt"), "w") as f:
            f.write("\n".join(not_found))
        print("\nMissing species written to not_found.txt")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(
            "Usage: python download_fungal_proteomes_by_directory.py "
            "species.txt output_dir/"
        )
        sys.exit(1)

    main(sys.argv[1], sys.argv[2])


# NOTE EXECUTION TIME: ~5 min
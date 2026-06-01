#!/usr/bin/env python3
# Adds a taxid column to main merged files by looking up each protein ID
# in its source tool file (DIAMOND or MMSEQS), matched by gene name.
# Usage: python3 taxid_harvest.py <main_dir> <diamond_dir> <mmseqs_dir>

import sys
import os
import glob

GENES = ["cGLR", "charon", "dredd", "fadd", "ikkB", "ikky", "relish", "sting"]

# Column names to look for in each tool's header (case-insensitive)
TAXID_COL = {
    "DIAMOND": "staxids",
    "MMSEQS":  "taxid"
}
# Protein ID column name in tool files (case-insensitive)
PROTID_COL = {
    "DIAMOND": "sseqid",
    "MMSEQS":  "target"
}

def find_file(directory, gene, keyword):
    """Find a filtered file for a given gene and keyword in a directory."""
    for pattern in [
        os.path.join(directory, f"*{gene}*{keyword}*filtered*"),
        os.path.join(directory, f"*{keyword}*{gene}*filtered*"),
    ]:
        hits = glob.glob(pattern)
        if hits:
            if len(hits) > 1:
                print(f"  [WARN] Multiple files for gene={gene}, keyword={keyword}: {hits} — using first")
            return hits[0]
    return None

def load_taxid_map(filepath, tool):
    """
    Build a dict {protein_id: taxid} from a tool file.
    Column indices are resolved from the header by name.
    """
    taxid_map = {}
    id_col_name    = PROTID_COL[tool].lower()
    taxid_col_name = TAXID_COL[tool].lower()

    with open(filepath) as f:
        headers = [h.strip().lower() for h in f.readline().rstrip("\n").split("\t")]

        id_idx    = next((i for i, h in enumerate(headers) if h == id_col_name),    None)
        taxid_idx = next((i for i, h in enumerate(headers) if h == taxid_col_name), None)

        if id_idx is None:
            print(f"  [ERROR] Column '{id_col_name}' not found in {filepath}")
            print(f"          Headers: {headers}")
            return taxid_map
        if taxid_idx is None:
            print(f"  [ERROR] Column '{taxid_col_name}' not found in {filepath}")
            print(f"          Headers: {headers}")
            return taxid_map

        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_idx, taxid_idx):
                continue
            protein_id = parts[id_idx].strip()
            taxid      = parts[taxid_idx].strip()
            taxid_map[protein_id] = taxid

    return taxid_map

def process_gene(gene, main_dir, diamond_dir, mmseqs_dir):
    main_file    = find_file(main_dir,    gene, "final_merged")
    diamond_file = find_file(diamond_dir, gene, "hits_refseq")
    mmseqs_file  = find_file(mmseqs_dir,  gene, "5i_Res")

    if not main_file:
        print(f"[{gene}] SKIP — main file not found in {main_dir}")
        return
    if not diamond_file:
        print(f"[{gene}] SKIP — DIAMOND file not found in {diamond_dir}")
        return
    if not mmseqs_file:
        print(f"[{gene}] SKIP — MMSEQS file not found in {mmseqs_dir}")
        return

    print(f"[{gene}] Loading DIAMOND taxids from: {os.path.basename(diamond_file)}")
    diamond_map = load_taxid_map(diamond_file, "DIAMOND")

    print(f"[{gene}] Loading MMSEQS taxids from:  {os.path.basename(mmseqs_file)}")
    mmseqs_map  = load_taxid_map(mmseqs_file,  "MMSEQS")

    out_path = main_file.replace(".tsv", "_with_taxid.tsv")
    missing  = 0
    written  = 0

    with open(main_file) as fin, open(out_path, "w") as fout:
        header = fin.readline().rstrip("\n")
        fout.write(header + "\ttaxid\n")

        for lineno, line in enumerate(fin, start=2):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                fout.write(line.rstrip("\n") + "\tNA\n")
                continue

            protein_id = parts[1].strip()  # col 2
            method     = parts[2].strip()  # col 3

            if method == "DIAMOND":
                taxid = diamond_map.get(protein_id)
            elif method == "MMSEQS":
                taxid = mmseqs_map.get(protein_id)
            else:
                print(f"  [WARN] Line {lineno}: unknown method '{method}' for protein '{protein_id}' — skipping")
                missing += 1
                continue

            if taxid is None:
                print(f"  [WARN] Line {lineno}: protein '{protein_id}' not found in {method} file — skipping")
                missing += 1
                continue

            fout.write(line.rstrip("\n") + f"\t{taxid}\n")
            written += 1

    print(f"[{gene}] Done — {written} lines written, {missing} skipped → {os.path.basename(out_path)}\n")

def main():
    if len(sys.argv) != 4:
        print("Usage: python3 taxid_harvest.py <main_dir> <diamond_dir> <mmseqs_dir>")
        sys.exit(1)

    main_dir, diamond_dir, mmseqs_dir = sys.argv[1], sys.argv[2], sys.argv[3]

    for d, label in [(main_dir, "main"), (diamond_dir, "diamond"), (mmseqs_dir, "mmseqs")]:
        if not os.path.isdir(d):
            print(f"[ERROR] {label} directory not found: {d}")
            sys.exit(1)

    for gene in GENES:
        process_gene(gene, main_dir, diamond_dir, mmseqs_dir)

if __name__ == "__main__":
    main()

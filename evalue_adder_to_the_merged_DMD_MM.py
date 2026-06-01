#!/usr/bin/env python3
# Adds evalue column to main merged files by looking up each protein ID
# in its source tool file (DIAMOND or MMSEQS), matched by gene name.
# Usage: python3 script.py <main_dir> <diamond_dir> <mmseqs_dir>

import sys
import os
import glob

GENES = ["cGLR", "charon", "dredd", "fadd", "ikkB", "ikky", "relish", "sting"]

def find_file(directory, gene, keyword):
    """Find a filtered file for a given gene and keyword in a directory."""
    pattern = os.path.join(directory, f"*{gene}*{keyword}*filtered*")
    hits = glob.glob(pattern)
    if not hits:
        # try the other order: keyword before gene
        pattern = os.path.join(directory, f"*{keyword}*{gene}*filtered*")
        hits = glob.glob(pattern)
    if len(hits) > 1:
        print(f"  [WARN] Multiple files found for gene={gene}, keyword={keyword}: {hits} — using first")
    return hits[0] if hits else None

def load_evalue_map(filepath, id_col=7, evalue_col_name="evalue"):
    """
    Build a dict {protein_id: evalue} from a tool file.
    id_col is 0-indexed (col 8 = index 7).
    Finds the evalue column by header name (case-insensitive).
    """
    evalue_map = {}
    with open(filepath) as f:
        headers = f.readline().rstrip("\n").split("\t")
        # find evalue column index by name
        evalue_idx = next(
            (i for i, h in enumerate(headers) if h.strip().lower() == evalue_col_name),
            None
        )
        if evalue_idx is None:
            print(f"  [ERROR] No '{evalue_col_name}' column found in {filepath}")
            print(f"          Headers found: {headers}")
            return evalue_map
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_col, evalue_idx):
                continue
            protein_id = parts[id_col].strip()
            evalue     = parts[evalue_idx].strip()
            evalue_map[protein_id] = evalue
    return evalue_map

def process_gene(gene, main_dir, diamond_dir, mmseqs_dir):
    # locate all three files for this gene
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

    print(f"[{gene}] Loading DIAMOND evalues from: {os.path.basename(diamond_file)}")
    diamond_map = load_evalue_map(diamond_file)

    print(f"[{gene}] Loading MMSEQS evalues from:  {os.path.basename(mmseqs_file)}")
    mmseqs_map  = load_evalue_map(mmseqs_file)

    out_path = main_file.replace(".tsv", "_with_evalue.tsv")
    missing  = 0
    written  = 0

    with open(main_file) as fin, open(out_path, "w") as fout:
        # write header with new evalue column appended
        header = fin.readline().rstrip("\n")
        fout.write(header + "\tevalue\n")

        for lineno, line in enumerate(fin, start=2):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                fout.write(line.rstrip("\n") + "\tNA\n")
                continue

            protein_id = parts[1].strip()   # col 2 (0-indexed: 1)
            method     = parts[2].strip()   # col 3 (0-indexed: 2)

            if method == "DIAMOND":
                evalue = diamond_map.get(protein_id)
            elif method == "MMSEQS":
                evalue = mmseqs_map.get(protein_id)
            else:
                print(f"  [WARN] Line {lineno}: unknown method '{method}' for protein '{protein_id}' — skipping")
                missing += 1
                continue

            if evalue is None:
                print(f"  [WARN] Line {lineno}: protein '{protein_id}' not found in {method} file — skipping")
                missing += 1
                continue

            fout.write(line.rstrip("\n") + f"\t{evalue}\n")
            written += 1

    print(f"[{gene}] Done — {written} lines written, {missing} skipped → {os.path.basename(out_path)}\n")

def main():
    if len(sys.argv) != 4:
        print("Usage: python3 script.py <main_dir> <diamond_dir> <mmseqs_dir>")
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

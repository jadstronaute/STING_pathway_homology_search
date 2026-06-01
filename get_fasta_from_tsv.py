#!/usr/bin/env python3
# Fetches protein FASTA sequences from NCBI for accessions listed in TSV files.
# Accepts individual .tsv files or directories. Input files are never modified.

import sys
import os
import csv
import time
import urllib.request
import urllib.error
import argparse
import glob

def fetch_fastas_in_batches(accessions, output_filepath):
    """Downloads FASTAs from NCBI in batches of 200 to respect rate limits."""
    accession_list = list(accessions)
    batch_size     = 200
    total_batches  = (len(accession_list) + batch_size - 1) // batch_size

    with open(output_filepath, 'w', encoding='utf-8') as out_f:
        for i in range(0, len(accession_list), batch_size):
            batch             = accession_list[i:i + batch_size]
            current_batch_num = (i // batch_size) + 1
            id_string         = ",".join(batch)
            url = (
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=protein&id={id_string}&rettype=fasta&retmode=text"
            )

            print(f"    -> Batch {current_batch_num}/{total_batches} ({len(batch)} sequences)...")

            try:
                req = urllib.request.Request(url)
                with urllib.request.urlopen(req) as response:
                    fasta_data = response.read().decode('utf-8')
                    if "Error" in fasta_data[:50] or "Nothing has been found" in fasta_data:
                        print(f"       [!] NCBI returned an error for some sequences in this batch.")
                    else:
                        out_f.write(fasta_data)
                # NCBI enforces a 3 requests/second limit — stay polite
                time.sleep(0.35)

            except urllib.error.URLError as e:
                print(f"       [!] Network error on batch {current_batch_num}: {e}")
            except Exception as e:
                print(f"       [!] Unexpected error on batch {current_batch_num}: {e}")

def process_tsv(tsv_path, output_dir, col_index):
    """Reads one TSV, collects unique accessions, and triggers the FASTA download."""
    filename       = os.path.basename(tsv_path)
    base_name      = os.path.splitext(filename)[0]
    out_fasta_path = os.path.join(output_dir, f"{base_name}.fasta")

    print(f"\n  [ ] {filename}")

    unique_accessions = set()
    with open(tsv_path, 'r', encoding='utf-8') as tsv_file:
        reader = csv.reader(tsv_file, delimiter='\t')
        next(reader, None)  # skip header
        for row in reader:
            if len(row) > col_index:
                accession = row[col_index].strip()
                if accession:
                    unique_accessions.add(accession)

    if not unique_accessions:
        print(f"       [!] No accessions found in column {col_index + 1} — skipping download.")
        return

    print(f"       {len(unique_accessions)} unique accessions found — fetching FASTAs...")
    fetch_fastas_in_batches(unique_accessions, out_fasta_path)
    print(f"       Saved to {out_fasta_path}")

def process_inputs(args):
    """Routes each input to process_tsv, handling both files and directories."""
    col_index = args.column - 1

    for input_path in args.inputs:
        input_path = input_path.rstrip('/\\')

        if os.path.isfile(input_path):
            # single file — output sits next to it
            if not input_path.endswith('.tsv'):
                print(f"[ERROR] '{input_path}' is not a .tsv file — skipping.")
                continue
            process_tsv(input_path, os.path.dirname(os.path.abspath(input_path)), col_index)

        elif os.path.isdir(input_path):
            # directory — output goes to <dir>_FASTAs/
            print(f"\n[>>] Processing directory: {input_path}")
            output_dir = f"{input_path}_FASTAs"
            os.makedirs(output_dir, exist_ok=True)
            print(f"[>>] Output directory: {output_dir}")

            tsv_files = glob.glob(os.path.join(input_path, "*.tsv"))
            if not tsv_files:
                print(f"     No .tsv files found — skipping.")
                continue
            for tsv_path in tsv_files:
                process_tsv(tsv_path, output_dir, col_index)

        else:
            print(f"[ERROR] '{input_path}' is not a valid file or directory — skipping.")

    print("\n[OK] All done.")

def build_parser():
    parser = argparse.ArgumentParser(
        prog="fasta_harvest.py",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=(
            "Fetch protein FASTA sequences from NCBI for accessions listed in TSV files.\n"
            "\n"
            "Accepts one or more input directories or individual .tsv files.\n"
            "For directories, all .tsv files inside are processed and output is written\n"
            "to a sibling <input_dir>_FASTAs/ directory.\n"
            "For individual files, the output .fasta is written to the same directory.\n"
            "Input files are never modified.\n"
            "\n"
            "NCBI rate limit: requests are spaced 0.35s apart (~3/sec). For large datasets\n"
            "consider registering an NCBI API key (allows 10 req/sec):\n"
            "  https://www.ncbi.nlm.nih.gov/account/"
        ),
        epilog=(
            "examples:\n"
            "  # single file — output goes next to the input file\n"
            "  python3 fasta_harvest.py results/mygene_hits.tsv\n"
            "\n"
            "  # single directory — output goes to results/_FASTAs/\n"
            "  python3 fasta_harvest.py results/\n"
            "\n"
            "  # mix of files and directories\n"
            "  python3 fasta_harvest.py results/ extra_hits/mygene.tsv rerun/\n"
            "\n"
            "  # accessions are in column 2 instead of the default\n"
            "  python3 fasta_harvest.py results/ -c 2\n"
        )
    )
    parser.add_argument(
        "inputs",
        nargs='+',
        metavar="INPUT",
        help="One or more .tsv files or directories containing .tsv files."
    )
    parser.add_argument(
        "-c", "--column",
        type=int,
        default=8,
        metavar="N",
        help="Column number (1-based) containing protein accession IDs. Default: 8."
    )
    return parser

def main():
    parser = build_parser()
    args   = parser.parse_args()
    process_inputs(args)

if __name__ == "__main__":
    main()

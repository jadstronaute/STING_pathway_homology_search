#!/usr/bin/env python3
"""
TaxID overlap summary between sequence hits (SSV) and structural hits (M8).
Usage: python taxid_compare.py <file.ssv> <file.m8>
"""

import sys
import argparse


def read_taxids(filepath, col_index, sep=None):
    """Read taxids from a specific column (0-based index)."""
    taxids = set()
    skipped = 0

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(sep) if sep else line.split()
            if len(parts) <= col_index:
                skipped += 1
                continue
            taxid = parts[col_index].strip()
            if taxid:
                taxids.add(taxid)

    if skipped:
        print(f"  Warning: {skipped} lines in {filepath} had fewer columns than expected.")
    return taxids


def print_summary(seq_ids, struct_ids):
    both       = seq_ids & struct_ids
    seq_only   = seq_ids - struct_ids
    struct_only = struct_ids - seq_ids
    total      = seq_ids | struct_ids

    col = 28

    print("\n── Results ─────────────────────────────────────")
    print(f"  {'Sequence hits only (SSV)':<{col}}: {len(seq_only)}")
    print(f"  {'Structural hits only (M8)':<{col}}: {len(struct_only)}")
    print(f"  {'Both':<{col}}: {len(both)}")
    print(f"  {'─' * (col + 5)}")
    print(f"  {'Total unique species':<{col}}: {len(total)}")

    if seq_only:
        print("\n── Sequence hits only (SSV) ─────────────────────")
        for t in sorted(seq_only):
            print(f"  {t}")

    if struct_only:
        print("\n── Structural hits only (M8) ────────────────────")
        for t in sorted(struct_only):
            print(f"  {t}")

    if both:
        print("\n── Both ─────────────────────────────────────────")
        for t in sorted(both):
            print(f"  {t}")

    print()


def main():
    parser = argparse.ArgumentParser(description='Compare taxids between SSV and M8 files')
    parser.add_argument('ssv', help='SSV file (taxid in column 2)')
    parser.add_argument('m8',  help='M8 file (taxid in column 20)')

    args = parser.parse_args()

    print(f"\nReading SSV : {args.ssv}")
    seq_ids = read_taxids(args.ssv, col_index=1)
    print(f"  {len(seq_ids)} unique taxids found.")

    print(f"Reading M8  : {args.m8}")
    struct_ids = read_taxids(args.m8, col_index=19, sep="\t")
    print(f"  {len(struct_ids)} unique taxids found.")

    print_summary(seq_ids, struct_ids)


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    main()

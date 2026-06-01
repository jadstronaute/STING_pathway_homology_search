#!/usr/bin/env python3
"""
DIVERSIFIED DATA FILTER
Focus: Keeping the 'Hard' hits (30-90%) to avoid model bias.
"""

import argparse
import os

def filter_chum():
    parser = argparse.ArgumentParser()
    parser.add_argument("-t", "--tool", choices=['diamond', 'mmseq'], required=True)
    parser.add_argument("-f", "--file", required=True)
    parser.add_argument("--low", type=float, default=30.0)
    parser.add_argument("--high", type=float, default=90.0)
    args = parser.parse_args()

    # Tool mapping
    cols = {"diamond": ("qcovhsp", "pident"), "mmseq": ("qcov", "fident")}
    cov_label, id_label = cols[args.tool]

    out_name = f"cutoff_{int(args.low)}_{int(args.high)}_{os.path.basename(args.file)}"
    output_path = os.path.join(os.path.dirname(args.file), out_name)

    with open(args.file, 'r') as infile, open(output_path, 'w', buffering=100000) as outfile:
        header = infile.readline()
        if not header: return
        outfile.write(header)
        
        parts = header.strip().split('\t')
        try:
            c_idx, i_idx = parts.index(cov_label), parts.index(id_label)
        except ValueError:
            print(f"Columns missing in {args.file}"); return

        for line in infile:
            row = line.split('\t') # Faster than strip().split()
            try:
                # The "Diversification" Check
                cov = float(row[c_idx])
                ident = float(row[i_idx])
                if args.tool == 'mmseq':
                    cov = cov*100
                    ident = ident *100
                if (args.low <= cov <= args.high) and (args.low <= ident <= args.high):
                    outfile.write(line)
            except (ValueError, IndexError):
                continue

if __name__ == "__main__":
    filter_chum()

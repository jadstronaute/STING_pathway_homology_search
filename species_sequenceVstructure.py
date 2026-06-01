#!/usr/bin/env python3
import sys
import os
import glob
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

GENES = ["cGLR", "charon", "dredd", "fadd", "ikky", "relish", "sting"]

def find_file(directory, gene, keywords):
    """Find a file containing the gene name and all specified keywords."""
    for root, _, files in os.walk(directory):
        for f in files:
            f_lower = f.lower()
            if gene.lower() in f_lower and all(k.lower() in f_lower for k in keywords):
                return os.path.join(root, f)
    return None

def clean_taxids(series):
    """Cleans a pandas Series of taxids and returns a set of unique valid string IDs."""
    # Convert to string, drop NaNs, drop empty, '0', or 'NA'
    cleaned = series.astype(str).str.replace(r'\.0$', '', regex=True).str.strip()
    valid = cleaned[~cleaned.isin(['nan', 'NA', 'None', '0', '', 'Unknown'])]
    return set(valid.unique())

def process_data(merged_dir, foldseek_dir):
    results = {
        'Gene': [],
        'Foldseek_Total': [],
        'Seq_Total': [],
        'DIAMOND_Only': [],
        'MMSEQS_Only': [],
        'Both_Seq': []
    }

    for gene in GENES:
        # We assume merged file has 'merged' or 'taxid' in the name based on previous steps
        merged_file = find_file(merged_dir, gene, ["merged"]) or find_file(merged_dir, gene, ["taxid"])
        foldseek_file = find_file(foldseek_dir, gene, ["foldseek"]) or find_file(foldseek_dir, gene, ["m8"])

        if not merged_file:
            print(f"[{gene}] SKIP: Could not find merged sequence file in {merged_dir}")
            continue
        if not foldseek_file:
            print(f"[{gene}] SKIP: Could not find foldseek file in {foldseek_dir}")
            continue

        # 1. Process Merged Sequence File
        try:
            df_merged = pd.read_csv(merged_file, sep='\t', low_memory=False)
            cols = [str(c).strip().lower() for c in df_merged.columns]
            df_merged.columns = cols

            taxid_col = next((c for c in cols if 'taxid' in c), None)
            method_col = next((c for c in cols if c in ['method', 'tool']), cols[2] if len(cols) > 2 else None)

            if not taxid_col or not method_col:
                print(f"[{gene}] SKIP: Missing taxid or method column in merged file.")
                continue

            dia_mask = df_merged[method_col].astype(str).str.upper().str.contains("DIAMOND")
            mms_mask = df_merged[method_col].astype(str).str.upper().str.contains("MMSEQ")

            dia_taxids = clean_taxids(df_merged.loc[dia_mask, taxid_col])
            mms_taxids = clean_taxids(df_merged.loc[mms_mask, taxid_col])

            # Calculate sets
            both = dia_taxids & mms_taxids
            dia_only = dia_taxids - both
            mms_only = mms_taxids - both
            seq_total = len(dia_taxids | mms_taxids)

        except Exception as e:
            print(f"[{gene}] Error reading merged file: {e}")
            continue

        # 2. Process Foldseek File
        try:
            df_fs = pd.read_csv(foldseek_file, sep='\t', low_memory=False)
            fs_cols = [str(c).strip().lower() for c in df_fs.columns]
            df_fs.columns = fs_cols

            fs_taxid_col = next((c for c in fs_cols if 'taxid' in c), None)
            if not fs_taxid_col:
                print(f"[{gene}] SKIP: Missing taxid column in foldseek file.")
                continue

            fs_taxids = clean_taxids(df_fs[fs_taxid_col])
            fs_total = len(fs_taxids)

        except Exception as e:
            print(f"[{gene}] Error reading foldseek file: {e}")
            continue

        # Append to results
        results['Gene'].append(gene)
        results['Foldseek_Total'].append(fs_total)
        results['Seq_Total'].append(seq_total)
        results['DIAMOND_Only'].append(len(dia_only))
        results['MMSEQS_Only'].append(len(mms_only))
        results['Both_Seq'].append(len(both))

        print(f"[{gene}] Analyzed. Seq Total: {seq_total} | Foldseek Total: {fs_total}")

    return pd.DataFrame(results)

def generate_plot(df):
    if df.empty:
        print("No data extracted to plot.")
        return

    # Save data to CSV
    csv_out = "unique_species_comparison.csv"
    df.to_csv(csv_out, index=False)
    print(f"\nData saved to {csv_out}")

    # Set up plot
    fig, ax = plt.subplots(figsize=(14, 8))
    x = np.arange(len(df['Gene']))
    width = 0.35

    # Sequence Bar (Stacked) - Coherent Blue Theme
    color_both = "#1A237E" # Deep Navy (Both)
    color_dia  = "#42A5F5" # Light Blue (Diamond Only)
    color_mms  = "#26C6DA" # Cyan (MMSEQS Only)

    bottom_mms = df['Both_Seq'] + df['DIAMOND_Only']

    p1 = ax.bar(x - width/2, df['Both_Seq'], width, label='Seq: In BOTH', color=color_both, edgecolor='white')
    p2 = ax.bar(x - width/2, df['DIAMOND_Only'], width, bottom=df['Both_Seq'], label='Seq: DIAMOND Only', color=color_dia, edgecolor='white')
    p3 = ax.bar(x - width/2, df['MMSEQS_Only'], width, bottom=bottom_mms, label='Seq: MMSEQS Only', color=color_mms, edgecolor='white')

    # Foldseek Bar (Solid)
    color_fs = "#FF7043" # Vibrant Orange
    p4 = ax.bar(x + width/2, df['Foldseek_Total'], width, label='Structure: Foldseek', color=color_fs, edgecolor='white')

    # Add total value labels on top of the bars
    for i in range(len(df)):
        # Seq Total Label
        ax.text(x[i] - width/2, df['Seq_Total'][i] + (df['Seq_Total'].max() * 0.01), 
                str(df['Seq_Total'][i]), ha='center', va='bottom', fontweight='bold', color='#1A237E')
        # Foldseek Total Label
        ax.text(x[i] + width/2, df['Foldseek_Total'][i] + (df['Foldseek_Total'].max() * 0.01), 
                str(df['Foldseek_Total'][i]), ha='center', va='bottom', fontweight='bold', color='#D84315')

    ax.set_ylabel('Number of Unique Species (TaxIDs)', fontsize=12, fontweight='bold')
    ax.set_title('Unique Species Discovered: Sequence vs Structure Methods', fontsize=16, fontweight='bold', pad=20)
    ax.set_xticks(x)
    ax.set_xticklabels(df['Gene'], rotation=45, ha='right', fontsize=11)
    
    # Grid and Legend
    ax.grid(axis='y', linestyle='--', alpha=0.6)
    ax.legend(title="Discovery Method", bbox_to_anchor=(1.02, 1), loc='upper left')

    plt.tight_layout()
    plot_out = 'unique_species_plot.png'
    plt.savefig(plot_out, dpi=300, bbox_inches='tight')
    print(f"Plot saved to {plot_out}")

def main():
    if len(sys.argv) != 3:
        print("Usage: python3 plot_species_compare.py <merged_seq_dir> <foldseek_dir>")
        sys.exit(1)

    merged_dir, foldseek_dir = sys.argv[1], sys.argv[2]
    
    print("Extracting TaxIDs and comparing sets...\n" + "-"*40)
    df = process_data(merged_dir, foldseek_dir)
    generate_plot(df)

if __name__ == "__main__":
    main()

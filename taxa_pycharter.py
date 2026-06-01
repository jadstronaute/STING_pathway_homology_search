#!/usr/bin/env python3
#!pip install matplotlib
import csv
import argparse
import sys
import os
import matplotlib.pyplot as plt

def generate_pie_charts():
    parser = argparse.ArgumentParser(description="Count taxa words and generate scientific pie charts.")
    # Notice nargs='+' allows multiple files!
    parser.add_argument("-f", "--files", nargs='+', required=True, help="Path to one or more TSV files")
    parser.add_argument("-w", "--words", nargs='+', required=True, help="Taxa words (Order matters: most specific first!)")
    parser.add_argument("-c", "--column", default="taxlineage", help="Name of the lineage column (default: taxlineage)")
    
    args = parser.parse_args()

    # The exact list of genes you want to isolate for the title
    known_genes = ["cGLR1", "cGLR2", "cGLR3", "cGLR4", "relish", "sting", 
                   "charon", "ikky", "ikkB", "fadd", "dredd"]

    # Use a professional, colorblind-friendly color palette
    color_palette = plt.cm.Set2.colors  

    for filepath in args.files:
        if not os.path.exists(filepath):
            print(f"Warning: File '{filepath}' not found. Skipping.")
            continue

        # 1. Clean the title: Extract ONLY the gene name
        filename = os.path.basename(filepath)
        gene_name = "Unknown_Gene"
        for gene in known_genes:
            if gene.lower() in filename.lower():
                gene_name = gene
                break

        print(f"Processing {gene_name} ({filename})...")

        search_terms = [word.lower() for word in args.words]
        counts = {term: 0 for term in search_terms}
        other_count = 0
        total_lines = 0

        # 2. Read the file and count (First Match Wins)
        try:
            with open(filepath, 'r', encoding='utf-8') as f:
                reader = csv.DictReader(f, delimiter='\t')
                
                if args.column not in reader.fieldnames:
                    print(f"  Error: Column '{args.column}' not found. Skipping.")
                    continue

                for row in reader:
                    total_lines += 1
                    lineage_text = row[args.column].lower()
                    
                    matched = False
                    for term in search_terms:
                        if term in lineage_text:
                            counts[term] += 1
                            matched = True
                            break # Stop checking once categorized!
                    
                    if not matched:
                        other_count += 1

        except Exception as e:
            print(f"  Error reading {filepath}: {e}")
            continue

        if total_lines == 0:
            print(f"  No data in {filepath}. Skipping plot.")
            continue

        # 3. Prepare data for the Pie Chart
        labels = []
        sizes = []
        
        # Keep original capitalization from user input for labels
        for idx, term in enumerate(search_terms):
            if counts[term] > 0:
                labels.append(args.words[idx])
                sizes.append(counts[term])
                
        if other_count > 0:
            labels.append("Other")
            sizes.append(other_count)

        # 4. Draw the Scientific Pie Chart
        plt.figure(figsize=(8, 8))
        
        # Wedgeprops adds a clean white line between slices for a professional look
        plt.pie(sizes, labels=labels, autopct='%1.1f%%', startangle=140, 
                colors=color_palette, textprops={'fontsize': 12},
                wedgeprops={'edgecolor': 'white', 'linewidth': 1.5})
        
        # Set the clean title
        plt.title(f"{gene_name}", fontsize=18, fontweight='bold', pad=20)
        
        # Add a subtitle with the total sequence count
        plt.suptitle(f"Total Hits: {total_lines}", fontsize=12, color='grey', y=0.88)

        # 5. Save the plot
        plt.tight_layout()
        out_filename = f"{gene_name}_taxa_pie.png"
        out_filepath = os.path.join(os.path.dirname(filepath), out_filename)
        
        plt.savefig(out_filepath, dpi=300, bbox_inches='tight')
        plt.close() # Close figure to free up memory

        print(f"  -> Saved chart to: {out_filepath}")

    print("\nAll charts generated successfully!")

if __name__ == "__main__":
    generate_pie_charts()

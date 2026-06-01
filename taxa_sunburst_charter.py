import csv
import argparse
import os
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

def run_sunburst():
    parser = argparse.ArgumentParser(description="Generate hierarchical sunburst charts.")
    parser.add_argument("-f", "--files", nargs='+', required=True)
    parser.add_argument("-w", "--words", nargs='+', required=True, help="Broadest to Most Specific")
    parser.add_argument("-c", "--column", default="taxlineage")
    parser.add_argument("--pdf", action="store_true")
    args = parser.parse_args()

    known_genes = ["cGLR1", "cGLR2", "cGLR3", "cGLR4", "relish", "sting", "charon", "ikky", "ikkB", "fadd", "dredd"]
    pdf_pages = PdfPages("taxa_sunburst_report.pdf") if args.pdf else None

    for filepath in args.files:
        if not os.path.exists(filepath): continue
        
        gene_name = next((g for g in known_genes if g.lower() in filepath.lower()), "Unknown")
        hierarchy_counts = [0] * len(args.words)
        species_seen = set()
        total_rows = 0

        with open(filepath, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                total_rows += 1
                lineage = row[args.column].lower()
                
                # Track unique species
                species = lineage.split(';')[-1].strip()
                if species:
                    species_seen.add(species)

                # Track hierarchy
                for i, word in enumerate(args.words):
                    if word.lower() in lineage:
                        hierarchy_counts[i] += 1
                    else:
                        break

        if hierarchy_counts[0] == 0:
            print(f"No matches for {gene_name} in {filepath}")
            continue

        # Plotting
        fig, ax = plt.subplots(figsize=(10, 10))
        size = 0.2  # Ring thickness
        
        for i in range(len(args.words)):
            radius = (i + 1) * size
            current_level_count = hierarchy_counts[i]
            
            # 1. Calculate the percentage relative to the TOTAL hits
            pct = (current_level_count / total_rows) * 100 if total_rows > 0 else 0
            
            data = [current_level_count, total_rows - current_level_count]
            
            # 2. Better Colors: 'Set3' provides distinct, light pastels for high text readability
            colors = [plt.cm.Set3(i % 12), (0, 0, 0, 0)]
            
            # 3. Add percentage to the label with a line break
            label_text = f"{args.words[i]}\n{pct:.1f}%" if current_level_count > 0 else ""
            labels = [label_text, ""]

            # Calculate the exact geometric middle of the current ring to keep text perfectly centered
            label_dist = (radius - size/2) / radius

            # 4. startangle=90 forces the slices to start at 12 o'clock, stacking them vertically
            ax.pie(data, radius=radius, colors=colors, labels=labels,
                   startangle=90, labeldistance=label_dist,
                   textprops={'fontsize': 10, 'fontweight': 'bold'},
                   wedgeprops=dict(width=size, edgecolor='white' if current_level_count > 0 else 'none'))

        plt.title(f"Gene: {gene_name}\nTotal Hits: {total_rows}\nUnique Species: {len(species_seen)}", 
                  fontsize=14, fontweight='bold', pad=20)

        if args.pdf:
            pdf_pages.savefig(fig)
        else:
            plt.savefig(f"{gene_name}_sunburst.png", dpi=300, bbox_inches='tight')
        plt.close()

    if pdf_pages:
        pdf_pages.close()
        print("Final PDF saved as taxa_sunburst_report.pdf")

if __name__ == "__main__":
    run_sunburst()

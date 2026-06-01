#when given different directories, from DMD (merged) and Foldseek, this script will,
#for every gene listed in GENES, count the number of unique species found in every file,
#allowing to compare diversity and stuff
GENES=("cGLR" "charon" "dredd" "fadd" "ikky" "relish" "sting")
echo "gene,unique_hits,tool" > hit_count.csv
for gene in "${GENES[@]}"; do 
for dir in "$@"; do 
count="NA"
tool="NA"
if [[ "$dir" == *Foldseek* ]]; then 
    for file in "$dir"/*; do       
        if [[ $file == *"$gene"*afdb50* && $file != *report* && -f $file ]]; then
            tool="foldseek"
            count=$(awk -F'\t' 'NR>1 {print $2}' "$file" | sort -u | wc -l | tr -d '[:space:]')
            echo "$gene,$count,$tool" >> hit_count.csv
        fi
    done
elif [[ "$dir" == *DMD* ]]; then
    
    for file in "$dir"/*"$gene"*filtered*; do
        if [[ -f "$file" ]]; then
            # DIAMOND: col3==DIAMOND, count unique accessions in col2
            tool="diamond"
            count=$(awk -F'\t' 'NR>1 && $3=="DIAMOND" {print $2}' "$file" | sort -u | wc -l | tr -d '[:space:]')
            if [[ "$gene" == ikkB ]]; then count=0; fi
            echo "$gene,$count,$tool" >> hit_count.csv

            # MMSEQS: col3==MMSEQS, count unique accessions in col2
            tool="mmseqs"
            count=$(awk -F'\t' 'NR>1 && $3=="MMSEQS" {print $2}' "$file" | sort -u | wc -l | tr -d '[:space:]')
            echo "$gene,$count,$tool" >> hit_count.csv
        fi
    done
fi
done
done

python3 << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import re

try:
    # 1. Load the CSV
    df = pd.read_csv('hit_count.csv')
    df.columns = [c.strip() for c in df.columns]
    target = 'unique_hits'

    # 2. Clean: keep only digits
    df[target] = df[target].astype(str).apply(lambda x: re.sub(r'\D', '', x))
    df[target] = pd.to_numeric(df[target], errors='coerce')
    df = df.dropna(subset=[target])

    if df.empty:
        print("❌ Still no numeric data!")
        exit(1)

    # 3. Separate structure-based (foldseek) and sequence-based (diamond + mmseqs)
    genes = ["cGLR", "charon", "dredd", "fadd", "ikky", "relish", "sting"]
    x = np.arange(len(genes))
    bar_width = 0.35

    foldseek_counts = []
    diamond_counts  = []
    mmseqs_counts   = []

    for gene in genes:
        g = df[df['gene'] == gene]
        foldseek_counts.append(g[g['tool'] == 'foldseek']['unique_hits'].sum())
        diamond_counts.append( g[g['tool'] == 'diamond']['unique_hits'].sum())
        mmseqs_counts.append(  g[g['tool'] == 'mmseqs']['unique_hits'].sum())

    foldseek_counts = np.array(foldseek_counts, dtype=float)
    diamond_counts  = np.array(diamond_counts,  dtype=float)
    mmseqs_counts   = np.array(mmseqs_counts,   dtype=float)

    # 4. Plot
    fig, ax = plt.subplots(figsize=(13, 6))

    # Structure-based bar (foldseek) — left of each gene
    ax.bar(x - bar_width/2, foldseek_counts, bar_width,
           label='Structure-based (Foldseek)', color='#4C9BE8')

    # Sequence-based bar (stacked: diamond bottom, mmseqs on top) — right of each gene
    ax.bar(x + bar_width/2, diamond_counts, bar_width,
           label='Sequence-based: DIAMOND', color='#E8734C')
    ax.bar(x + bar_width/2, mmseqs_counts, bar_width,
           bottom=diamond_counts,
           label='Sequence-based: MMSEQS', color='#F0B94A')

    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=30, ha='right')
    ax.set_ylabel('Unique hit count')
    ax.set_title('Unique hit count by gene and tool')
    ax.legend()
    plt.tight_layout()
    plt.savefig('hits_comparison.png', dpi=150)
    print("✅ SUCCESS! Plot saved as hits_comparison.png")

    # Print summary table
    summary = df.pivot_table(index='gene', columns='tool', values=target, aggfunc='sum')
    print(summary)

except Exception as e:
    print(f"❌ Python Error: {e}")
EOF

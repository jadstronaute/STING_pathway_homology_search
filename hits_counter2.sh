#when given different directories, from DMD, MMSeqs and Foldseek, this script will,
#for every gene listed in GENES, count the number of unique species found in every file,
#allowing to compare diversity and stuff

GENES=("cGLR" "charon" "dredd" "fadd" "ikkB" "ikky" "relish" "sting")
echo "gene,unique_hits,tool" > hit_count.csv

for gene in "${GENES[@]}"; do 
    for dir in "$@"; do 
        #if [[ ( "$file" == *"$gene"*tsv || "$file" == *"foldseek"*"$gene"* ) ]] ; then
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
            
            
            elif [[ ( "$dir" == *isoform* ) ]]; then
                    for file in "$dir"/*"$gene"*tsv; do
                        if [[ "$file" == *_5i_* ]]; then
                            tool="mmseqs"
                            count=$(awk -F'\t' 'NR>1 {print $8}' "$file" | sort -u | wc -l | tr -d '[:space:]')
                        fi

                        if [[ "$file" == *DIAMOND* ]]; then
                            tool="diamond"
                            count=$( awk -F'\t' 'NR>1 {print $8}' "$file" | sort -u | wc -l | tr -d '[:space:]')
                            if [[ "$gene" == ikkB ]]; then count=$((0)) 
                            fi    #this line removes ikkB from the counting because it's out of the scale of other genes
                        fi
                        echo "$gene,$count,$tool" >> hit_count.csv
                    done
            fi
            

        #fi
    done
done

python3.11 << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import re

try:
    # 1. Load and clean the CSV
    df = pd.read_csv('hit_count.csv')
    df.columns = [c.strip() for c in df.columns]
    target = 'unique_hits'

    df[target] = df[target].astype(str).apply(lambda x: re.sub(r'\D', '', x))
    df[target] = pd.to_numeric(df[target], errors='coerce')
    df = df.dropna(subset=[target])

    if df.empty:
        print(" Still no numeric data!")
        exit(1)

    # 2. Create Pivot for plotting
    pivot_df = df.pivot_table(index='gene', columns='tool', values=target)
    
    # 3. GLOBAL FONT SETTINGS (The Magic Fix)
    # This scales up all text elements uniformly
    plt.rcParams.update({
        'font.size': 14,          # Global default text size
        'axes.titlesize': 18,     # Chart title size
        'axes.labelsize': 16,     # X and Y axis titles size
        'xtick.labelsize': 13,    # X-axis tick labels (gene names)
        'ytick.labelsize': 13,    # Y-axis tick labels (numbers)
        'legend.fontsize': 13     # Legend text size
    })
    
    # 4. Plotting
    # Note: added rot=0 to keep gene names horizontal if they fit, 
    # but since we have many genes, rot=45 or rot=90 prevents overlapping.
    ax = pivot_df.plot(kind='bar', figsize=(14, 7), rot=45)
    
    plt.title('Unique Hit Count by Tool', pad=20, fontweight='bold')
    plt.ylabel('Count', labelpad=15)
    plt.xlabel('Gene', labelpad=15)
    
    # Adjust the legend layout so it doesn't block data
    plt.legend(title='Tool', title_fontsize=14, loc='upper right')
    
    # tight_layout so labels don't clip off the image edges
    plt.tight_layout()
    plt.savefig('hits_comparison.png', dpi=300) # dpi=300 makes the image ultra-sharp for reports
    
    print(" Success: plot created.")

except Exception as e:
    print(f"Python Error: {e}")
EOF

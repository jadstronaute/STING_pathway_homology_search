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
python3 << 'EOF'
import pandas as pd
import matplotlib.pyplot as plt
import re

try:
    # 1. Load the CSV
    df = pd.read_csv('hit_count.csv')
    df.columns = [c.strip() for c in df.columns]
    target = 'unique_hits'

    # 2. THE SLEDGEHAMMER: 
    # This regex looks at every cell and keeps ONLY digits 0-9. 
    # It deletes spaces, tabs, NBSPs, and weird hidden symbols.
    df[target] = df[target].astype(str).apply(lambda x: re.sub(r'\D', '', x))
    
    # 3. Convert to actual integers
    df[target] = pd.to_numeric(df[target], errors='coerce')
    
    # Drop any rows that are now NaN (completely empty)
    df = df.dropna(subset=[target])

    if df.empty:
        print("❌ Still no numeric data! Let's check the CSV content directly.")
        exit(1)

    # 4. Create Pivot for plotting
    pivot_df = df.pivot_table(index='gene', columns='tool', values=target)
    
    # 5. Plotting
    pivot_df.plot(kind='bar', figsize=(12, 6))
    plt.title('Unique Hit Count by Tool')
    plt.ylabel('Count')
    plt.tight_layout()
    plt.savefig('hits_comparison.png')
    
    print("✅ SUCCESS! Plot created.")
    print(pivot_df.head())

except Exception as e:
    print(f"❌ Python Error: {e}")
EOF
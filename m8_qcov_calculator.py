import pandas as pd
import os
import sys

def calculate_coverage(target_dir):
    # Supported extensions
    ext = '.m8'
    
    # Verify directory
    if not os.path.isdir(target_dir):
        print(f"Error: {target_dir} is not a valid directory.")
        return

    for filename in os.listdir(target_dir):
        if filename.endswith(ext) and "_coverage" not in filename:
            file_path = os.path.join(target_dir, filename)
            output_path = os.path.join(target_dir, filename.replace(ext, f"_coverage{ext}"))
            
            try:
                # Load the m8 file
                df = pd.read_csv(file_path, sep='\t')
                
                # Standardize column names (strip whitespace)
                df.columns = [c.strip() for c in df.columns]

                # Check for required columns
                if 'qlen' not in df.columns or 'qaln' not in df.columns:
                    print(f"Skipping {filename}: Required headers 'qlen' or 'qaln' not found.")
                    continue

                # 1. Clean qaln: remove dashes '-' and handle potential non-string data
                # 2. Calculate length of the cleaned alignment
                # 3. Calculate coverage percentage
                
                def get_clean_len(seq):
                    s = str(seq)
                    return len(s.replace('-', ''))

                clean_aln_len = df['qaln'].apply(get_clean_len)
                
                # Coverage = (Clean Aln Length / Query Total Length) * 100
                df['qcov_perc'] = (clean_aln_len / df['qlen']) * 100

                # Save the new TSV/m8
                df.to_csv(output_path, sep='\t', index=False)
                print(f"Processed: {filename} -> {os.path.basename(output_path)}")

            except Exception as e:
                print(f"Failed to process {filename}: {e}")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 calc_coverage.py <directory>")
    else:
        calculate_coverage(sys.argv[1])

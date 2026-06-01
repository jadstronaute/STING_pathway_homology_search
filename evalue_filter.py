import pandas as pd
import sys
import os

def process_directory(target_dir, cutoff):
    # Supported extensions
    extensions = ('.tsv', '.m8')
    
    for filename in os.listdir(target_dir):
        # Skip already filtered files or non-TSV/M8 files
        if filename.startswith('evalue_') or not filename.endswith(extensions):
            continue
            
        filepath = os.path.join(target_dir, filename)
        output_path = os.path.join(target_dir, f"evalue_{filename}")

        try:
            # Load TSV (assuming tab-separated)
            df = pd.read_csv(filepath, sep='\t')
            
            # Find the exact column named 'evalue' (case-insensitive)
            # Use .strip() to handle hidden spaces in headers
            df.columns = [c.strip() for c in df.columns]
            e_col = [c for c in df.columns if c.lower() == 'evalue']

            if not e_col:
                print(f"Skipping {filename}: No 'evalue' column found.")
                continue

            col_name = e_col[0]

            # Convert column to numeric (handles scientific notation automatically)
            df[col_name] = pd.to_numeric(df[col_name], errors='coerce')
            
            # Filter and save
            filtered_df = df[df[col_name] < cutoff]
            filtered_df.to_csv(output_path, sep='\t', index=False)
            print(f"Processed {filename}: Kept {len(filtered_df)} rows.")

        except Exception as e:
            print(f"Error processing {filename}: {e}")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 filter_evalue.py <directory> [cutoff]")
        sys.exit(1)

    folder = sys.argv[1]
    threshold = float(sys.argv[2]) if len(sys.argv) > 2 else 0.001
    
    process_directory(folder, threshold)
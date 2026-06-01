import pandas as pd
from ete3 import NCBITaxa
import sys
import os

# Initialize NCBI database
ncbi = NCBITaxa()

# We now want 6 levels to include Species
DESIRED_RANKS = ['phylum', 'class', 'order', 'family', 'genus', 'species']

def get_arthropod_lineage(taxid):
    """Returns a 6-level string: Phylum; Class; Order; Family; Genus; Species."""
    try:
        if pd.isna(taxid) or taxid == 0:
            return "Unknown"
        
        # 1. Get the full path of TaxIDs
        lineage = ncbi.get_lineage(int(taxid))
        
        # 2. Map IDs to Ranks and Names
        rank_dict = ncbi.get_rank(lineage)           # {taxid: 'rank'}
        name_dict = ncbi.get_taxid_translator(lineage) # {taxid: 'scientific name'}
        
        # 3. Build a lookup for this specific hit
        # This handles cases where ranks might be missing
        hit_data = {rank_dict[tid]: name_dict[tid] for tid in lineage}
        
        # 4. Validation: Ensure it belongs to Arthropoda
        if hit_data.get('phylum') != 'Arthropoda':
            return "Non-Arthropod"

        # 5. Extract our 6 levels. Using .get(rank, "N/A") keeps the column count stable.
        full_path = [hit_data.get(rank, "N/A") for rank in DESIRED_RANKS]
        return "; ".join(full_path)

    except Exception:
        return "Error"

def process_file(input_file):
    if not os.path.exists(input_file):
        print(f"File {input_file} not found.")
        return

    # Read TSV (assuming tab-separated)
    df = pd.read_csv(input_file, sep='\t')
    df.columns = [c.strip().lower() for c in df.columns]

    if 'taxid' not in df.columns:
        print(f"Error: Missing 'taxid' column in {input_file}")
        return

    print(f"Processing {input_file}...")

    # Optimization: Cache unique TaxIDs
    unique_ids = df['taxid'].unique()
    tax_map = {tid: get_arthropod_lineage(tid) for tid in unique_ids}

    # Map the new column
    df['arthropod_taxonomy'] = df['taxid'].map(tax_map)

    # Output naming
    base, ext = os.path.splitext(input_file)
    output_file = f"{base}_taxonomy{ext}"
    
    df.to_csv(output_file, sep='\t', index=False)
    print(f" Success! Saved to {output_file}")

if __name__ == "__main__":
    if len(sys.argv) > 1:
        process_file(sys.argv[1])
    else:
        print("Usage: python3 filter_arthropoda_species.py <your_file.m8>")

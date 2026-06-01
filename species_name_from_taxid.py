#!/usr/bin/env python3
import sys
from ete3 import NCBITaxa

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 taxid_to_name.py input.txt")
        sys.exit(1)

    input_file = sys.argv[1]
    
    # Initialize ETE3 Taxonomy database
    # This will download the database (sqlite) on the first run
    ncbi = NCBITaxa()

    try:
        with open(input_file, 'r') as f:
            for line in f:
                parts = line.split()
                if len(parts) < 2:
                    continue
                
                # The first number is your count, the second is the TaxID
                count = parts[0]
                taxid_str = parts[1].strip()
                
                try:
                    # ETE3 expects integers for IDs
                    taxid_int = int(taxid_str)
                    
                    # get_taxid_translator returns a dict: {int_id: "Name"}
                    name_map = ncbi.get_taxid_translator([taxid_int])
                    
                    # Get the name, default to 'Unknown' if not in database
                    species_name = name_map.get(taxid_int, "Unknown Species")
                    
                except ValueError:
                    species_name = "Invalid TaxID Format"
                except Exception:
                    species_name = "Not Found in local DB"

                # Output: Original Count | TaxID | Species Name
                print(f"{count}\t{taxid_str}\t{species_name}")

    except FileNotFoundError:
        print(f"Error: File '{input_file}' not found.")
        sys.exit(1)

if __name__ == "__main__":
    main()

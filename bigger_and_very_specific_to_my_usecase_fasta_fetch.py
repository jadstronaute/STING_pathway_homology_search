#!/usr/bin/env python3
import sys
import os
import csv
import time
import urllib.request
import urllib.error
import argparse
import glob

def fetch_fastas_in_batches(accessions, output_filepath):
    """Downloads FASTAs in batches of 200 to avoid NCBI timeouts/bans."""
    accession_list = list(accessions)
    batch_size = 200
    total_batches = (len(accession_list) // batch_size) + (1 if len(accession_list) % batch_size > 0 else 0)

    with open(output_filepath, 'w', encoding='utf-8') as out_f:
        for i in range(0, len(accession_list), batch_size):
            batch = accession_list[i:i + batch_size]
            current_batch_num = (i // batch_size) + 1
            
            # Join the batch with commas for the NCBI API
            id_string = ",".join(batch)
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={id_string}&rettype=fasta&retmode=text"
            
            print(f"    -> Fetching batch {current_batch_num}/{total_batches} ({len(batch)} sequences)...")
            
            try:
                # Make the request to NCBI
                req = urllib.request.Request(url)
                with urllib.request.urlopen(req) as response:
                    fasta_data = response.read().decode('utf-8')
                    
                    # Some NCBI errors return as text instead of HTTP errors, let's catch obvious ones
                    if "Error" in fasta_data[:50] or "Nothing has been found" in fasta_data:
                        print(f"       [!] Warning: NCBI returned an error for some sequences in this batch.")
                    else:
                        out_f.write(fasta_data)
                        
                # 🛑 CRITICAL: Be polite to the server. NCBI limits requests to 3 per second.
                time.sleep(0.35) 
                
            except urllib.error.URLError as e:
                print(f"       [!] Network Error on batch {current_batch_num}: {e}")
            except Exception as e:
                print(f"       [!] Unexpected Error on batch {current_batch_num}: {e}")

def process_directories():
    parser = argparse.ArgumentParser(description="Extract accessions from TSVs and download FASTAs magically.")
    # nargs='+' means it accepts one OR MORE directories!
    parser.add_argument("directories", nargs='+', help="Path(s) to the directory containing your TSV files.")
    
    args = parser.parse_args()

    for target_dir in args.directories:
        # Strip trailing slashes just in case
        target_dir = target_dir.rstrip('/\\')
        
        if not os.path.isdir(target_dir):
            print(f"❌ Oops! '{target_dir}' is not a valid directory. Skipping!")
            continue

        print(f"\n✨ Entering directory: {target_dir}")
        
        # Create the equivalent output directory (e.g., "MyFolder_FASTAs")
        output_dir = f"{target_dir}_FASTAs"
        os.makedirs(output_dir, exist_ok=True)
        print(f"📁 Created output haven: {output_dir}")

        # Find all TSV files in the directory
        tsv_files = glob.glob(os.path.join(target_dir, "*.tsv"))
        
        if not tsv_files:
            print(f"   No .tsv files found here. Moving on!")
            continue

        for tsv_path in tsv_files:
            filename = os.path.basename(tsv_path)
            base_name = os.path.splitext(filename)[0]
            out_fasta_path = os.path.join(output_dir, f"{base_name}.fasta")
            
            print(f"  📝 Reading {filename}...")
            
            unique_accessions = set() # A 'set' automatically removes duplicates!
            
            # STRICTLY READ-ONLY ('r') - Your files are completely safe!
            with open(tsv_path, 'r', encoding='utf-8') as tsv_file:
                reader = csv.reader(tsv_file, delimiter='\t')
                
                # Delete/Skip the header
                next(reader, None) 
                
                for row in reader:
                    # Make sure the row actually has at least 8 columns before grabbing index 7
                    if len(row) >= 8:
                        accession = row[7].strip()
                        if accession:
                            unique_accessions.add(accession)

            if not unique_accessions:
                print(f"   [!] No accessions found in {filename}. Skipping download.")
                continue

            print(f"   🧬 Found {len(unique_accessions)} unique accessions. Summoning FASTAs...")
            fetch_fastas_in_batches(unique_accessions, out_fasta_path)
            print(f"   ✅ Saved to {out_fasta_path}")

    print("\n🎉 All done! The magic has concluded.")

if __name__ == "__main__":
    process_directories()

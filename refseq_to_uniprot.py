#!/usr/bin/env python3
import requests
import time
import csv
import sys
import argparse
import itertools

# UniProt API Base URL
API_URL = 'https://rest.uniprot.org/idmapping'

def map_refseq_to_uniprot(ids):
    # 1. Submit the job
    print(f"[*] Submitting {len(ids)} IDs to UniProt...", file=sys.stderr)
    try:
        submit_res = requests.post(
            f"{API_URL}/run",
            data={'from': 'RefSeq_Protein', 'to': 'UniProtKB', 'ids': ','.join(ids)}
        )
        submit_res.raise_for_status()
        job_id = submit_res.json()['jobId']
    except Exception as e:
        print(f"\n[-] Failed to submit job: {e}", file=sys.stderr)
        sys.exit(1)
    
    print(f"[*] Job ID: {job_id}", file=sys.stderr)
    print(f"[*] Waiting for UniProt servers to process...", file=sys.stderr)

    # 2. Poll for completion with a spinner and timer
    start_time = time.time()
    spinner = itertools.cycle(['|', '/', '-', '\\'])
    
    while True:
        try:
            status_res = requests.get(f"{API_URL}/status/{job_id}")
            status_res.raise_for_status()
            job_data = status_res.json()
            status = job_data.get('jobStatus', 'RUNNING')
        except Exception:
            status = "CONNECTION_ERROR"

        if status == 'FINISHED':
            # Clear the line before moving on
            sys.stderr.write('\r' + ' ' * 60 + '\r')
            print(f"[+] Job finished in {int(time.time() - start_time)}s!", file=sys.stderr)
            break
        elif status == 'FAILED':
            print(f"\n[-] UniProt job failed.", file=sys.stderr)
            sys.exit(1)
        else:
            # Live update in terminal
            elapsed = int(time.time() - start_time)
            sys.stderr.write(f"\r{next(spinner)} Status: {status} | Elapsed: {elapsed}s | (Ctrl+C to cancel)")
            sys.stderr.flush()
            time.sleep(2) # Checking every 2 seconds for faster feedback

    # 3. Get the results
    sys.stderr.write("\r[*] Downloading results...")
    sys.stderr.flush()
    results_res = requests.get(f"{API_URL}/results/{job_id}")
    results_res.raise_for_status()
    print("\n[+] Download complete.", file=sys.stderr)
    return results_res.json().get('results', [])

def main():
    parser = argparse.ArgumentParser(description="Map RefSeq IDs to UniProt with live progress.")
    parser.add_argument("input", help="Input TSV file")
    parser.add_argument("-o", "--output", help="Output TSV file", default="mapped_results.tsv")
    args = parser.parse_args()

    original_ids = []
    try:
        with open(args.input, 'r') as f:
            reader = csv.reader(f, delimiter='\t')
            for row in reader:
                if row and row[0].strip():
                    original_ids.append(row[0].strip())
    except FileNotFoundError:
        print(f"Error: Could not find {args.input}")
        sys.exit(1)

    if not original_ids:
        print("Error: Input file is empty.")
        sys.exit(1)

    # Call the mapping function
    results = map_refseq_to_uniprot(original_ids)

    # Process results
    mapping_dict = {res['from']: res['to'] for res in results}

    # Write the output
    with open(args.output, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['RefSeq_ID', 'UniProt_Accession'])
        
        success_count = 0
        for oid in original_ids:
            # Check for exact match or version-stripped match
            uniprot_id = mapping_dict.get(oid) or mapping_dict.get(oid.split('.')[0], "Not Found")
            if uniprot_id != "Not Found":
                success_count += 1
            writer.writerow([oid, uniprot_id])

    print(f"\n[!] Successfully mapped {success_count}/{len(original_ids)} IDs.")
    print(f"[!] Results saved to: {args.output}")

if __name__ == "__main__":
    main()

import csv
import argparse
import sys

def count_multiple_taxa():
    parser = argparse.ArgumentParser(description="Count occurrences of multiple taxa words in a TSV file.")
    parser.add_argument("-f", "--file", required=True, help="Path to the TSV file")
    # Using nargs='+' allows the user to provide one or more words
    parser.add_argument("-w", "--words", nargs='+', required=True, help="Taxon words to search for (e.g., Metazoa Bee Arthropoda)")
    parser.add_argument("-c", "--column", default="taxlineage", help="Name of the lineage column (default: taxlineage)")
    
    args = parser.parse_args()

    # Initialize a dictionary to store counts: { 'word': count }
    # We store them in lowercase for easier matching later
    search_terms = [word.lower() for word in args.words]
    counts = {term: 0 for term in search_terms}
    total_lines = 0

    try:
        with open(args.file, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f, delimiter='\t')
            
            # Check if the column exists
            if args.column not in reader.fieldnames:
                print(f"Error: Column '{args.column}' not found in {args.file}")
                print(f"Available columns: {', '.join(reader.fieldnames)}")
                sys.exit(1)

            # Process line by line
            for row in reader:
                total_lines += 1
                lineage_text = row[args.column].lower()
                
                # Check each search term against the lineage text
                for term in search_terms:
                    if term in lineage_text:
                        counts[term] += 1

        # Print Summary Report
        print(f"{'Taxon':<20} | {'Count':<10} | {'Percentage':<10}")
        print("-" * 45)
        
        for term, count in counts.items():
            percentage = (count / total_lines * 100) if total_lines > 0 else 0
            # Print the original word from input args to maintain casing in output
            original_word = args.words[search_terms.index(term)]
            print(f"{original_word:<20} | {count:<10} | {percentage:>8.2f}%")
        
        print("-" * 45)
        print(f"Total rows processed: {total_lines}")

    except FileNotFoundError:
        print(f"Error: File '{args.file}' not found.")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

if __name__ == "__main__":
    count_multiple_taxa()

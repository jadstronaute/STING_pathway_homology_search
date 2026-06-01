#!/bin/bash

################################################################################
# NCBI FASTA FETCHER
# Use: Fetches protein or nucleotide sequences from NCBI via Accession ID.
#
# OPTIONS:
#   -p <ID>    Fetch a PROTEIN sequence (Default). 
#              Example: ./get_fasta.sh -p NP_788360.2
#   -n <ID>    Fetch a NUCLEIC ACID sequence. 
#              Example: ./get_fasta.sh -n NM_001271854.1
#   -h         Display this help menu.
#
# DEFAULT BEHAVIOR:
#   If no option is provided, the script assumes the ID is a Protein.
################################################################################

# Default settings
DB="protein"
ACCESSION=""

# Parse options
while getopts "p:n:h" opt; do
  case $opt in
    p)
      DB="protein"
      ACCESSION=$OPTARG
      ;;
    n)
      DB="nuccore"
      ACCESSION=$OPTARG
      ;;
    h)
      # Display the header from the script itself
      sed -n '3,18p' "$0" | sed 's/# //'
      exit 0
      ;;
    \?)
      echo "Invalid option. Use -h for help." >&2
      exit 1
      ;;
  esac
done

# If no flags were used, take the first positional argument as a Protein ID
if [ -z "$ACCESSION" ]; then
    if [ -z "$1" ]; then
        echo "Error: No Accession ID provided. Use -h for help."
        exit 1
    fi
    ACCESSION=$1
    DB="protein"
fi

OUT_FILE="${ACCESSION}.fasta"

echo "Fetching ${ACCESSION} from NCBI (${DB} database)..."

# Fetch using curl
# rettype=fasta: format
# retmode=text: plain text
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=${DB}&id=${ACCESSION}&rettype=fasta&retmode=text" > "$OUT_FILE"

# Validation
if [ ! -s "$OUT_FILE" ] || grep -q "Error" "$OUT_FILE" || grep -q "Empty" "$OUT_FILE"; then
    echo "Error: Could not find ${DB} accession '${ACCESSION}'."
    rm -f "$OUT_FILE"
    exit 1
else
    echo "Success! Saved to ${OUT_FILE}"
    # Show header preview
    head -n 1 "$OUT_FILE"
fi


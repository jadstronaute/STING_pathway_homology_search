#!/bin/bash

# Default skip pattern (empty)
SKIP_WORD=""

# Parse options
while getopts "s:" opt; do
  case $opt in
    s) SKIP_WORD="$OPTARG" ;;
    *) echo "Usage: $0 [-s skip_word] file1.tsv file2.tsv"; exit 1 ;;
  esac
done

# Shift arguments so $@ only contains filenames
shift $((OPTIND-1))

HEADER="query\ttarget\tpident\talnlen\tmismatch\tgapopen\tqstart\tqend\ttstart\ttend\tprob\tevalue\tbits\tqlen\ttlen\tqaln\ttaln\ttca\ttseq\ttaxid\ttaxname"

for file in "$@"; do
    if [ ! -f "$file" ]; then
        continue
    fi

    # Skip if the filename contains the specified word
    if [ -n "$SKIP_WORD" ] && [[ "$file" == *"$SKIP_WORD"* ]]; then
        echo "Skipping $file: Matches skip pattern '$SKIP_WORD'."
        continue
    fi

    # Check if header already exists
    FIRST_WORD=$(head -n 1 "$file" | awk '{print $1}')
    if [ "$FIRST_WORD" == "query" ]; then
        echo "Skipping $file: Header already exists."
        continue
    fi

    echo "Processing $file..."
    echo -e "$HEADER" | cat - "$file" > "${file}.tmp" && mv "${file}.tmp" "$file"
done

echo "Done."

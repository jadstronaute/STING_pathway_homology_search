import argparse
import os

def filter_chum():
    parser = argparse.ArgumentParser()
    parser.add_argument("-t", "--tool", choices=['diamond', 'mmseq', 'foldseek'], required=True)
    parser.add_argument("-f", "--file", required=True)
    parser.add_argument("--low", type=float, default=30.0)
    parser.add_argument("--high", type=float, default=90.0)
    args = parser.parse_args()

    # Tool mapping
    # Diamond: uses internal defaults
    # MMSeqs: uses internal defaults (0-1 scale)
    # Foldseek: uses the custom 'qcov_perc' we generated and 'pident' (0-100 scale)
    cols = {
        "diamond": ("qcovhsp", "pident"),
        "mmseq": ("qcov", "fident"),
        "foldseek": ("qcov_perc", "pident")
    }
    
    if args.tool not in cols: return
    cov_label, id_label = cols[args.tool]

    out_name = f"cutoff_{int(args.low)}_{int(args.high)}_{os.path.basename(args.file)}"
    output_path = os.path.join(os.path.dirname(args.file), out_name)

    with open(args.file, 'r') as infile, open(output_path, 'w', buffering=100000) as outfile:
        header = infile.readline()
        if not header: return
        outfile.write(header)
        
        parts = [p.strip().lower() for p in header.split('\t')]
        try:
            c_idx = parts.index(cov_label.lower())
            i_idx = parts.index(id_label.lower())
        except ValueError:
            print(f"Columns {cov_label}/{id_label} missing in {args.file}")
            return

        for line in infile:
            row = line.split('\t')
            try:
                cov = float(row[c_idx])
                ident = float(row[i_idx])

                # Normalize MMSeqs (0-1 to 0-100)
                # Foldseek and Diamond are already 0-100 in your edited files
                if args.tool == 'mmseq':
                    cov *= 100
                    ident *= 100
                
                # Diversification Check
                if (args.low <= cov <= args.high) and (args.low <= ident <= args.high):
                    outfile.write(line)
            except (ValueError, IndexError):
                continue

if __name__ == "__main__":
    filter_chum()

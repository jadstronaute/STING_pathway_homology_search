#!/usr/bin/env python3
"""
Gene distribution plotter
Usage: python gene_distribution.py <input_file>

Input file format (tab-separated):
  <gene_count>  <taxid>  <species_name>
"""

import sys
import argparse
from collections import Counter


def parse_file(filepath):
    valid = []
    invalid = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 3:
                print(f"  Skipping malformed line: {line!r}")
                continue

            try:
                count = int(parts[0])
            except ValueError:
                print(f"  Skipping line with non-integer count: {line!r}")
                continue

            taxid = parts[1].strip()
            name  = parts[2].strip()

            if ';' in taxid or 'invalid' in name.lower():
                invalid.append({'count': count, 'taxid': taxid, 'name': name})
            else:
                valid.append({'count': count, 'taxid': taxid, 'name': name})

    return valid, invalid


def print_summary(valid, invalid):
    if not valid:
        print("No valid entries found.")
        return

    counts = [e['count'] for e in valid]
    total  = sum(counts)
    mean   = total / len(counts)
    median = sorted(counts)[len(counts) // 2]

    freq = Counter(counts)
    mode = max(freq, key=freq.get)

    print("\n── Summary ─────────────────────────────")
    print(f"  Valid species    : {len(valid)}")
    print(f"  Invalid TaxIDs   : {len(invalid)}")
    print(f"  Total genes      : {total}")
    print(f"  Mean  genes/sp.  : {mean:.2f}")
    print(f"  Median           : {median}")
    print(f"  Mode             : {mode} (x{freq[mode]} species)")
    print(f"  Min / Max        : {min(counts)} / {max(counts)}")

    if invalid:
        print("\n── Invalid entries ─────────────────────")
        for e in invalid:
            print(f"  TaxID {e['taxid']!r:20s}  {e['name']}")

    print()


def plot_bar(valid):
    """Terminal bar chart, sorted descending by gene count."""
    if not valid:
        return

    sorted_data = sorted(valid, key=lambda e: e['count'], reverse=True)
    max_count   = sorted_data[0]['count']
    max_name_len = max(len(e['name']) for e in sorted_data)
    bar_width   = 40

    print("── Gene count per species ───────────────")
    for e in sorted_data:
        name  = e['name'].ljust(max_name_len)
        bar   = '█' * round(e['count'] / max_count * bar_width)
        print(f"  {name}  {bar} {e['count']}")
    print()


def plot_matplotlib(valid, output=None):
    """Matplotlib horizontal bar chart."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not found. Install it with: pip install matplotlib")
        return

    sorted_data = sorted(valid, key=lambda e: e['count'])
    names  = [e['name'] for e in sorted_data]
    counts = [e['count'] for e in sorted_data]
    max_c  = max(counts)

    colors = ['#185FA5' if c == max_c else '#85B7EB' for c in counts]

    fig, ax = plt.subplots(figsize=(10, max(4, len(names) * 0.5 + 1)))
    bars = ax.barh(names, counts, color=colors, edgecolor='none', height=0.6)

    for bar, val in zip(bars, counts):
        ax.text(bar.get_width() + 0.05, bar.get_y() + bar.get_height() / 2,
                str(val), va='center', ha='left', fontsize=10)

    ax.set_xlabel('Number of genes')
    ax.set_title('Gene count per species')
    ax.spines[['top', 'right']].set_visible(False)
    ax.xaxis.grid(True, alpha=0.3, linestyle='--')
    ax.set_axisbelow(True)
    plt.tight_layout()

    if output:
        plt.savefig(output, dpi=150)
        print(f"  Plot saved to: {output}")
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description='Gene distribution plotter')
    parser.add_argument('input', help='Tab-separated input file')
    parser.add_argument('--plot', choices=['terminal', 'matplotlib'], default='terminal',
                        help='Plot type (default: terminal)')
    parser.add_argument('--save', metavar='FILE',
                        help='Save matplotlib plot to file (e.g. plot.png)')
    args = parser.parse_args()

    print(f"\nReading: {args.input}")
    valid, invalid = parse_file(args.input)
    print(f"  {len(valid)} valid, {len(invalid)} invalid entries found.")

    print_summary(valid, invalid)

    if args.plot == 'terminal':
        plot_bar(valid)
    else:
        plot_matplotlib(valid, output=args.save)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    main()

#!/usr/bin/env python3
"""Split a multi-FASTA file into per-species files and remove duplicates.

Pipeline:
  1. Every sequence is upper-cased.
  2. A canonical species name (Genus_epithet) is extracted from each
     header. If no binomial pair is found, the extractor falls back to a known
     epithet.
  3. Each sequence is appended to <out_dir>/<Genus>_<epithet>.fasta
     (the directory is created if it does not exist).
  4. Each per-species file is de-duplicated:
       - equal-length identical sequences -> keep exactly one copy
       - a shorter sequence that is a strict substring of a longer
         one -> drop the shorter one
  5. Statistics ([taxon]: [number of unique sequences]) are printed
     to stdout.

Usage:
  python split_and_dedup.py <input.fasta> [--out-dir alignments]
"""

import os
import re
import argparse
from collections import defaultdict
from Bio import SeqIO

KNOWN_EPITHETS_TO_GENUS = {
    'macarong': 'Hylomys',
    'microtinus': 'Hylomys',
    'suillus': 'Hylomys',
    'maxi': 'Hylomys',
    'megalotis': 'Otohylomys',
    'parvus': 'Hylomys',
    'dorsalis': 'Hylomys',
    'gymnura': 'Echinosorex',
    'sinensis': 'Neotetracus',
    'hainanensis': 'Neohylomys',
    'vietnamensis': 'Neohylomys',
    'truei': 'Podogymnura',
}

# Qualifier words that may legally appear BETWEEN a genus and an epithet
# in open nomenclature: 'Hylomys cf. suillus', 'Hylomys aff. suillus',
# 'Hylomys nr. suillus'. Lowercase, with and without trailing dot.
INTEREPITHET_QUALIFIERS = {'cf', 'aff', 'nr'}

# Header tokenisation and species extraction
def extract_species(header):
    """Return a canonical 'Genus_epithet' species string from a header.
    """
    tokens = [t for t in re.split(r'[^A-Za-z0-9]+', header) if t]
    for tok in tokens:
        lowcased_token = tok.lower().rstrip('.')
        if lowcased_token in KNOWN_EPITHETS_TO_GENUS:
            return f"{KNOWN_EPITHETS_TO_GENUS[lowcased_token]}_{lowcased_token}"


# Deduplication
def dedup_records(records):
    """Remove duplicates from a list of SeqRecord objects."""
    for rec in records:
        rec.seq = rec.seq.upper()

    seq_strings = [str(r.seq) for r in records]

    substring_drops = set()
    for i in range(len(seq_strings)):
        if seq_strings[i] in substring_drops:
            continue
        for j in range(len(seq_strings)):
            if i == j:
                continue
            a, b = seq_strings[i], seq_strings[j]
            if len(a) < len(b) and a in b:
                substring_drops.add(a)
                break
    seen = set()
    kept = []
    n_identical_dropped = 0
    n_substring_dropped = 0
    for rec, s in zip(records, seq_strings):
        if s in substring_drops:
            n_substring_dropped += 1
            continue
        if s in seen:
            n_identical_dropped += 1
            continue
        seen.add(s)
        kept.append(rec)

    n_dropped = n_identical_dropped + n_substring_dropped
    return kept, n_identical_dropped, n_substring_dropped, n_dropped


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', help='input multi-FASTA file')
    parser.add_argument('--out-dir', default='alignments',
                        help='output directory for per-species files '
                             '(default: alignments)')
    args = parser.parse_args()

    # Read all records, group by extracted species
    species_to_records = defaultdict(list)

    with open(args.input) as fh:
        for rec in SeqIO.parse(fh, 'fasta'):
            rec.seq = rec.seq.upper()
            # Usage of custom function
            species = extract_species(rec.description)
            species_to_records[species].append(rec)

    os.makedirs(args.out_dir, exist_ok=True)

    # Per-species: deduplicate, write, collect stats
    print(f"Input file:    {args.input}")
    print(f"Output dir:    {args.out_dir}")
    print(f"Species found: {len(species_to_records)}")
    print()
    print(f"{'Taxon':<35} {'Before':>7} {'Identical':>10} "
          f"{'Substring':>10} {'After':>7}")

    total_before = 0
    total_after = 0
    total_ident = 0
    total_sub = 0
    for species in sorted(species_to_records):
        records = species_to_records[species]
        before = len(records)
        kept, n_ident, n_sub, n_drop = dedup_records(records)
        after = len(kept)

        total_before += before
        total_after += after
        total_ident += n_ident
        total_sub += n_sub

        fname = re.sub(r'[^A-Za-z0-9._-]', '_', species) + '.fasta'
        out_path = os.path.join(args.out_dir, fname)
        SeqIO.write(kept, out_path, 'fasta')

        # Human-readable species lable
        label = species.replace('_', ' ')
        print(f"{label:<35} {before:>7} {n_ident:>10} "
              f"{n_sub:>10} {after:>7}")

    print(f"{'TOTAL':<35} {total_before:>7} {total_ident:>10} "
          f"{total_sub:>10} {total_after:>7}")
    print()
    print("Per-species files written to:", args.out_dir)


if __name__ == '__main__':
    main()

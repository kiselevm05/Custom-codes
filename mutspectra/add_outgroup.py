#!/usr/bin/env python3
"""
Add a CytB outgroup sequence to each per-species FASTA in a directory.

For each file <Genus>_<epithet>.fasta in the input directory:
  1. The species name is derived from the filename.
  2. The NCBI taxonomy ID (taxid) for that species is looked up via
     Entrez.esearch on the taxonomy database.
  3. The parent taxid is fetched with Entrez.efetch.
  4. Entrez.esearch on the nucleotide DB finds a complete CytB CDS in
     the parent taxon, excluding the current species and excluding
     whole mitochondrial genomes. If nothing is found at this level,
     the script walks up to the parent-of-parent and retries (recursive).
  5. The first hit is fetched as FASTA, upper-cased, renamed to
     'OUTGRP_<Genus>_<epithet>' and prepended to the file.
  6. The result is written to <out_dir>/<filename>.

Usage:
  python add_outgroup.py --in-dir alignments --out-dir alignments_outgr \\
      --email your@email.com [--api-key KEY] [--dry-run]
"""

import os
import sys
import argparse
from time import sleep
from Bio import Entrez, SeqIO


OUTGROUP_PREFIX = 'OUTGRP'

def find_taxid(species_name):
    """Look up the NCBI taxid for a species name.
    Returns the first matching id as a string, or None if no match.
    """
    query = species_name.replace('_', ' ')
    handle = Entrez.esearch(db='taxonomy', term=query)
    record = Entrez.read(handle)
    handle.close()
    ids = record.get('IdList', [])
    return ids[0] if ids else None


def find_parent_taxid(taxid):
    """Get the parent taxid of a given taxid from the taxonomy DB."""
    handle = Entrez.efetch(db='taxonomy', id=taxid, retmode='xml')
    records = Entrez.read(handle)
    handle.close()
    return records[0]['ParentTaxId']


def find_outgroup_seq_id(parent_taxid, self_taxid):
    """Find a CytB CDS record in parent_taxid, excluding self_taxid.

    If nothing is found at this level, walk up to the parent-of-parent
    and retry recursively.
    """
    term = (f"complete cds AND cytb AND txid{parent_taxid}[Organism] "
            f"NOT txid{self_taxid}[Organism] NOT genome")
    handle = Entrez.esearch(db='nucleotide', term=term, retmax=1)
    record = Entrez.read(handle)
    handle.close()
    ids = record.get('IdList', [])
    if ids:
        return ids[0]
    # Nothing at this level: walk up one step and retry.
    grandparent = find_parent_taxid(parent_taxid)
    if grandparent == parent_taxid or grandparent == '1':
        # Reached the root of the taxonomy without finding anything.
        return None
    return find_outgroup_seq_id(grandparent, parent_taxid)


def fetch_record(seq_id):
    """Fetch a GenBank record as FASTA."""
    handle = Entrez.efetch(db='nucleotide', id=seq_id,
                           rettype='fasta', retmode='text')
    rec = SeqIO.read(handle, 'fasta')
    handle.close()
    return rec

# Filename / species handling

def species_from_filename(filename):
    """Extract a 'Genus_epithet' species string from a filename.
    """
    base = filename
    parts = base.split('.')[0].split('_')
    # Expecting Genus_epithet. If there are more underscores,
    # take the first two tokens
    if len(parts) >= 2:
        return f"{parts[0]}_{parts[1]}"
    return base

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--in-dir', default='alignments',
                        help='directory with per-species FASTA files '
                             '(default: alignments)')
    parser.add_argument('--out-dir', default='alignments_outgr',
                        help='directory for output files with outgroup '
                             '(default: alignments_outgr)')
    parser.add_argument('--email', required=True, default='2386944@gmail.com',
                        help='your email address (required by NCBI Entrez)')
    parser.add_argument('--api-key', default='8545b87ccd4b3358d74ca013b193fb405108',
                        help='NCBI API key (refresh every new day of this script usage)')
    parser.add_argument('--sleep-every', type=int, default=10,
                        help='sleep 60 s after every N files '
                             '(default: 10)')
    parser.add_argument('--dry-run', action='store_true',
                        help="don't call NCBI; just print what would "
                             "be queried per file")
    args = parser.parse_args()

    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key

    os.makedirs(args.out_dir, exist_ok=True)

    files = sorted(f for f in os.listdir(args.in_dir))
    if not files:
        sys.exit(f"No FASTA files found in {args.in_dir}")

    print(f"Input dir:  {args.in_dir}")
    print(f"Output dir: {args.out_dir}")
    print(f"Files:      {len(files)}")
    print(f"Email:      {args.email}")
    if args.dry_run:
        print("Mode:       DRY RUN (no NCBI calls)")
    print()

    for n, fname in enumerate(files, 1):
        species = species_from_filename(fname)
        species_human = species.replace('_', ' ')
        print(f"[{n}/{len(files)}] {fname}")
        print(f"        species: {species_human}")

        if args.dry_run:
            if species.endswith('_sp'):
                genus = species.split('_')[0]
                print(f"        (would look up genus '{genus}' in NCBI "
                      f"taxonomy, then find parent and a CytB outgroup)")
            else:
                print(f"        (would look up '{species_human}' in NCBI "
                      f"taxonomy, then find parent and a CytB outgroup)")
            continue

        # Look up taxid for the species
        self_taxid = find_taxid(species)
        if self_taxid is None and species.endswith('_sp'):
            # Unidentified species: fall back to the genus.
            genus = species.split('_')[0]
            print(f"        no taxid for '{species_human}'; "
                  f"falling back to genus '{genus}'")
            self_taxid = find_taxid(genus)
        if self_taxid is None:
            print(f"        ERROR: no taxid found; skipping")
            continue

        # Find parent + outgroup
        parent_taxid = find_parent_taxid(self_taxid)
        print(f"        taxid={self_taxid}, parent_taxid={parent_taxid}")

        outgroup_seq_id = find_outgroup_seq_id(parent_taxid, self_taxid)
        if outgroup_seq_id is None:
            print(f"        ERROR: no outgroup CytB found; skipping")
            continue
        print(f"        outgroup sequence id: {outgroup_seq_id}")

        outgroup_record = fetch_record(outgroup_seq_id)
        outgroup_record.seq = outgroup_record.seq.upper()

        # Rename the outgroup
        desc_tokens = outgroup_record.description.split(' ')
        if len(desc_tokens) >= 3:
            genus_o = desc_tokens[1]
            epithet_o = desc_tokens[2]
        else:
            genus_o, epithet_o = 'Unknown', 'sp'
        outgroup_record.id = f"{OUTGROUP_PREFIX}_{genus_o}_{epithet_o}"
        outgroup_record.description = ''
        print(f"        outgroup: {outgroup_record.id}")

        # Prepend outgroup to the file
        in_path = os.path.join(args.in_dir, fname)
        records = list(SeqIO.parse(in_path, 'fasta'))
        out_path = os.path.join(args.out_dir, fname)
        SeqIO.write([outgroup_record] + records, out_path, 'fasta')
        print(f"        written: {out_path} "
              f"({1 + len(records)} records)")

        # Rate limiting
        if n % args.sleep_every == 0 and n < len(files):
            print(f"        ... sleeping 60 s to respect NCBI rate limit ...")
            sleep(60)


if __name__ == '__main__':
    main()

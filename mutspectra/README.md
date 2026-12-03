# Scripts for analysing mutspectra using NeMu pipeline 

(like in Iliushchenko et al., 2025, https://doi.org/10.1093/molbev/msae261)

## add_outgroup.py

Add an outgroup CytB nucleotide sequence to each per-species FASTA in a directory.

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
  add_outgroup.py --in-dir alignments --out-dir alignments_outgr \\
      --email your@email.com [--api-key KEY] [--dry-run]

## aplit_and_dedup.py

Split a multi-FASTA file into per-species files and remove duplicates.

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
  split_and_dedup.py <input.fasta> [--out-dir alignments]
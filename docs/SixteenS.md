# 16S reference database

The database installer keeps the existing Sipprverse 16S references at
`sixteens_full/` and installs the updated RefSeq targeted-loci references
separately at `sixteens_refseq/sixteens_full/`. This allows the old and updated
references to remain available for side-by-side testing.

The updated reference is generated from the packaged `sequence.txt` and
`renaming.csv` files. `sequence.txt` contains one Nuccore accession per line.
`renaming.csv` is a headerless, tab-delimited mapping from each accession and
description to its renamed FASTA title. The installer fetches the records from
NCBI Entrez in batches, verifies that the returned accessions match the input
list, and applies the supplied titles.

The installed layout contains:

- `sixteens_full/bait/bacterial_filtered.fa`: all fetched sequences.
- `sixteens_full/genera/<Genus>/<Genus>.fa`: sequences grouped using the first
  taxonomy word after the pipe in each renamed title.
- `sixteens_full/kma/sixteens.*`: KMA index built from the combined FASTA.

This layout is compatible with the existing BLAST-and-mapping 16S workflow.
To use it through that workflow, pass the `sixteens_refseq` directory as its
`reference_file_path`; the legacy suite default remains unchanged. The installer
builds the KMA index for the updated reference set. The KMA workflow can also
build an index lazily when one is missing.

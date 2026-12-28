[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# Genomic k-mer Similarity Tool

A k-mer-based genomic similarity search tool developed as part of the 2024–2025 MISO Bioinformatics Master's programme. It aims to identify homologous regions between a query sequence and a reference genome, using k-mers as anchors.

## Workflow

1. Extract exact motifs from a genome sequence in FASTA format.
2. Split the query sequence into k-mers.
3. Filter low-complexity k-mers using Shannon entropy.
4. Search for k-mers in the reference genome and group nearby hits.
5. Merge overlapping or sufficiently close hits.
6. Refine candidate regions using local Smith–Waterman alignment.

## Requirements and tests

- Python 3.x.
- Dependencies listed in the original README: NumPy and argparse.
- Doctests are embedded in function docstrings and can be run with:

    python -m doctest *.py

## Example files

The repository documentation refers to two demonstration files: chr22.fa (chromosome 22 reference sequence) and Chr22_queries.fa (two query sequences, query_N1 and query_N2). Check that these files are present in the repository before running the examples.

## Main scripts

| Script | Purpose |
| --- | --- |
| Motif_finder.py | FASTA parsing and exact seed-motif search. |
| Generate_kmers.py | K-mer generation and Shannon-entropy filtering. |
| Genome.py | Genome k-mer indexing and motif lookup. |
| Search_in_refgenome.py | Search, grouping and merging of hits. |
| HitsAlign.py | Local Smith–Waterman alignment of candidate hits. |
| AlignmentTools.py | Utilities to extend candidate regions and write alignments. |
| main.py | Orchestrates the steps as a complete pipeline. |

## Usage examples

Search for a seed in a reference genome:

    python Motif_finder.py chr22.fa -s ATGCG

Generate and filter k-mers from a sequence:

    python Generate_kmers.py "CAGGTGGGATCCAGCGGACCAGGGCTCTGTCCCCAGTCAGCATGTGCAG" -k 11 -t 0.5

Run the complete workflow:

    python main.py --fasta chr22.fa --query Chr22_queries.fa --kmer_length 11 --entropy_threshold 0.5 --seed_length 7 --distance_threshold 5 --min_hits 3 --output result_file.txt

For one query only, add \`--query_id "query_N1"\`.

## Results

The documented output files contain alignment scores, aligned sequences, identity percentages and gap percentages. Exact filenames and output formats should be checked against the code version being run.

## Licence and project context

The repository states that it is distributed under the MIT licence. Developed as part of the 2024–2025 MISO Bioinformatics Master's programme by Mahdi Attabi and Mhmed Zahir.

## Authors

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)
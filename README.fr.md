[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# Genomic k-mer Similarity Tool

Outil de recherche de similarité génomique basé sur les k-mers, développé dans le cadre du Master Bioinformatique MISO 2024–2025. Il vise à identifier des régions homologues entre une séquence requête et un génome de référence, en utilisant des k-mers comme points d’ancrage.

## Pipeline

1. Extraction de motifs exacts dans une séquence génomique au format FASTA.
2. Découpage de la requête en k-mers.
3. Filtrage des k-mers de faible complexité à l’aide de l’entropie de Shannon.
4. Recherche des k-mers dans le génome de référence et regroupement des hits proches.
5. Fusion des hits chevauchants ou suffisamment proches.
6. Raffinement des régions candidates par alignement local Smith–Waterman.

## Prérequis et tests

- Python 3.x.
- Dépendances indiquées dans le README d’origine : NumPy et argparse.
- Des doctests sont intégrés aux docstrings et peuvent être lancés avec :

    python -m doctest *.py

## Fichiers d’exemple

Le dépôt documente deux fichiers de démonstration : chr22.fa (séquence de référence du chromosome 22) et Chr22_queries.fa (deux séquences requêtes, query_N1 et query_N2). Vérifier leur présence dans le dépôt avant de lancer les exemples.

## Scripts principaux

| Script | Rôle |
| --- | --- |
| Motif_finder.py | Lecture FASTA et recherche d’occurrences exactes d’une graine. |
| Generate_kmers.py | Génération des k-mers et filtrage par entropie de Shannon. |
| Genome.py | Indexation des k-mers d’un génome et recherche de motifs. |
| Search_in_refgenome.py | Recherche, regroupement et fusion des hits. |
| HitsAlign.py | Alignement local des hits avec Smith–Waterman. |
| AlignmentTools.py | Fonctions utilitaires pour étendre les régions et écrire les alignements. |
| main.py | Orchestration des étapes dans un pipeline complet. |

## Exemples d’utilisation

Rechercher une graine dans le génome :

    python Motif_finder.py chr22.fa -s ATGCG

Générer et filtrer les k-mers d’une séquence :

    python Generate_kmers.py "CAGGTGGGATCCAGCGGACCAGGGCTCTGTCCCCAGTCAGCATGTGCAG" -k 11 -t 0.5

Exécuter le pipeline complet :

    python main.py --fasta chr22.fa --query Chr22_queries.fa --kmer_length 11 --entropy_threshold 0.5 --seed_length 7 --distance_threshold 5 --min_hits 3 --output result_file.txt

Pour une requête spécifique, ajouter \`--query_id "query_N1"\`.

## Résultats

Le pipeline documente des fichiers de sortie contenant les scores d’alignement, les séquences alignées, les pourcentages d’identité et les gaps. Les noms et formats exacts doivent être vérifiés à partir de la version du code exécutée.

## Licence et contexte

Le dépôt indique une licence MIT. Projet réalisé dans le cadre du Master Bioinformatique — parcours MISO 2024–2025, par Mahdi Attabi et Mhmed Zahir.

## Auteurs

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)
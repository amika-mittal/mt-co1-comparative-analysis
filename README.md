# Human–Chimpanzee Mitochondrial COI DNA Comparison

### A Beginner Bioinformatics Research Project Using Python

## 1. Project Overview

This project explores the computational comparison of selected mitochondrial COI DNA sequences from humans and chimpanzees.

Using Python and bioinformatics tools, the project investigates nucleotide composition, GC content and pairwise sequence identity to understand genetic similarities between the selected sequences.

## 2. Research Objectives

- Analyse selected human and chimpanzee mitochondrial COI DNA sequences.
- Calculate nucleotide frequencies (A, T, G and C).
- Compare GC content between the sequences.
- Perform global pairwise sequence alignment.
- Explore the application of Python in computational biology.

## 3. Tools and Technologies

- **Python** – Programming and sequence analysis.
- **Biopython** – DNA sequence handling and pairwise alignment.
- **Matplotlib** – Graphical representation of GC content.

## 4. Methodology

1. Read DNA sequences from FASTA files.
2. Validate and process nucleotide sequences.
3. Calculate nucleotide frequencies.
4. Determine GC content.
5. Perform global pairwise sequence alignment.
6. Calculate sequence identity.
7. Generate a GC-content comparison graph.

## 5. Key Findings

| Parameter | Human | Chimpanzee |
|---|---:|---:|
| Sequence length | 1,542 bp | 1,542 bp |
| GC content | 46.24% | 45.98% |
| A count | 419 | 413 |
| T count | 410 | 420 |
| G count | 250 | 256 |
| C count | 463 | 453 |

**Reported pairwise sequence identity: 91.31%**

These findings indicate substantial similarity between the selected COI fragments.

*Note: Results are from the documented program run and should be independently reproduced using the original input sequences.*

## 6. Limitations

- The analysis uses one selected sequence from each species.
- Only the mitochondrial COI region is studied.
- Results do not represent whole-genome similarity.
- Sequence identity depends on alignment methodology and scoring parameters.

## 7. Future Scope

- Compare additional organisms.
- Investigate multiple mitochondrial genes.
- Explore larger biological datasets.
- Develop additional sequence visualisations.
- Explore advanced bioinformatics techniques.

## 8. Repository Contents

- `Human_Chimpanzee_COI_DNA_Analysis_Final_Report.pdf` – Research documentation.
- `Human_Chimpanzee_COI_DNA_Analysis_Refined.py` – Python analysis program.

## 9. Running the Project

Install the required libraries:

```bash
py -m pip install biopython matplotlib
```

Keep the Python script and the following input files in the same directory:

- `human_COI.fasta`
- `chimpanzee_COI.fasta`

Run the Python script using IDLE or your preferred Python environment.

**Note:** The FASTA input files are required but are not currently included in this repository.

## 10. Learning Outcomes

This project provided practical exposure to:

- Computational biology
- DNA sequence analysis
- Python programming
- Bioinformatics tools
- Pairwise sequence alignment
- Biological data visualisation

---

**Research Area:** Computational Biology | Bioinformatics | Genetics

**Project Type:** Independent Academic Research Project

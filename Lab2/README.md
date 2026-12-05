# Bioinformatics Sequence Analysis

## Description
An integrated Streamlit application for protein sequence analysis and pairwise sequence alignment, developed as part of the Bioinformatics II (SECB3103) coursework.

## Features

### Lab 1 – Protein Analysis
- Retrieve protein sequences using NCBI Entrez.
- Display protein information.
- Calculate sequence length.
- Calculate molecular weight.
- Calculate isoelectric point (pI).
- Display amino acid composition.

### Lab 2 – Pairwise Sequence Alignment
- Perform global alignment using the Needleman-Wunsch algorithm.
- Perform local alignment using the Smith-Waterman algorithm.
- Customize match scores.
- Customize mismatch scores.
- Customize gap penalties.
- Display alignment scores.
- Display aligned sequences.
- Visualize scoring matrices.
- Highlight alignment backtrace paths.

## Technologies Used
- Python
- Streamlit
- Pandas
- Biopython

## Installation

Install the required dependencies:

```bash
pip install -r requirements.txt
```

## Running the Application

Run the following command in your terminal:

```bash
streamlit run app.py
```

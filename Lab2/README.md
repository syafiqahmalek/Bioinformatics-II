
# Bioinformatics Sequence Analysis

## Description
This project is an integrated Streamlit application for protein analysis and pairwise sequence alignment.

## Features

### Lab 1 - Protein Analysis
- Retrieve protein sequences using NCBI Entrez.
- Display protein information.
- Calculate sequence length.
- Calculate molecular weight.
- Calculate isoelectric point.
- Display amino acid composition.

### Instruction 2 - Pairwise Sequence Alignment
- Global alignment using Needleman-Wunsch algorithm.
- Local alignment using Smith-Waterman algorithm.
- Customizable match score.
- Customizable mismatch score.
- Customizable gap penalty.
- Display alignment score.
- Display aligned sequences.
- Display scoring matrix.
- Highlight backtrace path.

## Technologies
- Python
- Streamlit
- Pandas
- Biopython

## Installation

Install dependencies:

```bash
pip install -r requirements.txt
```

## Run Application

```bash
streamlit run app.py
```

# BioInsight 🧬
### An Integrated Bioinformatics Analysis Platform

BioInsight is a Python-based bioinformatics platform built with Streamlit and Biopython. It provides an interactive environment for analyzing DNA, RNA, and protein sequences, performing sequence alignment, exploring NCBI records, and constructing phylogenetic trees.

## Features

### 1. DNA Analysis
- Nucleotide composition and sequence statistics.
- GC and AT content calculation.
- Transcription and reverse complement.
- Six-frame translation.
- Open Reading Frame (ORF) detection.
- Sequence quality indicators.

### 2. RNA Analysis
- RNA sequence statistics.
- Translation in three reading frames.
- ORF detection.
- Sequence quality indicators.

### 3. Protein Analysis
- Amino acid composition.
- Molecular weight and theoretical isoelectric point.
- GRAVY and instability index.
- Hydrophobicity profile.
- Motif scanning and physicochemical properties.

### 4. FASTA Tools
- FASTA parsing and inspection.
- Sequence filtering and extraction.
- Duplicate sequence detection.
- Basic sequence type identification.

### 5. NCBI Integration
- Retrieve sequence records using accession numbers.
- Retrieve FASTA sequences and GenBank metadata.

### 6. BLAST Analysis
- Remote BLASTN and BLASTP searches.
- Alignment and HSP inspection.
- Identity, query coverage, and E-value reporting.

### 7. Sequence Alignment
- Global and local pairwise alignment.
- DNA and protein alignment.
- Alignment statistics.

### 8. Multiple Sequence Alignment
- MAFFT-based multiple sequence alignment.
- Consensus sequence generation.
- Conservation and gap analysis.

### 9. Phylogenetic Analysis
- Distance matrix calculation.
- Neighbor-Joining and UPGMA.
- Bootstrap analysis.
- Rectangular and circular tree visualization.
- Newick export.

## Technologies

- Python
- Streamlit
- Biopython
- MAFFT
- Pandas
- NumPy
- Matplotlib
- Plotly
- ReportLab

## Installation

### Requirements
- Python 3.14.4 (tested development environment)
- MAFFT 7.526
- Internet connection for NCBI and remote BLAST features

### Setup

Clone the repository:

```bash
git clone YOUR_GITHUB_REPOSITORY_URL
cd BioInsight
```

Create a virtual environment:

```bash
python -m venv .venv
```

Activate it on Windows:

```powershell
.venv\Scripts\Activate.ps1
```

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

Install MAFFT separately and make sure its executable is accessible.

Run the application:

```bash
streamlit run app.py
```

## Scientific Notes and Limitations

- Sequence similarity does not independently establish biological function or orthology.
- GC content and sequence-composition metrics do not replace sequencing quality scores such as Phred scores.
- Protein secondary-structure fractions are propensity-based estimates, not experimental structures or advanced structure predictions.
- Pairwise and multiple sequence alignment results depend on scoring parameters and algorithm choices.
- Phylogenetic results depend on the selected evolutionary model, distance method, and input alignment.
- Bootstrap support measures the consistency of inferred groupings under resampling; it is not the probability that a clade is true.
- Remote NCBI and BLAST services depend on network availability and external service limits.

## Intended Use

BioInsight is an educational and research-support tool for exploring common bioinformatics workflows. Results should be interpreted in their biological context and validated using appropriate scientific methods.

## Author

**Hassan Mohamed Khalil**

Biotechnology Graduate  
Faculty of Agriculture – Ain Shams University

## License

This project is intended for educational and research purposes.

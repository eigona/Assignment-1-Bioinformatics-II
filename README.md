# Assignment-1-Bioinformatics-II

An interactive multipage bioinformatics web application built with **Streamlit** for **SECB3103 (Bioinformatics II)**. This repository integrates coursework from Lab 1 through the Sequence Matching lab into a single unified dashboard.

---

## 📋 Features & Coursework Modules

### 1. Lab 1 — PMF Protein Identification
* Identifies candidate proteins from Peptide Mass Fingerprinting (PMF) peak lists against a FASTA database (`candidates.fasta`) using theoretical enzymatic digestion and amino acid mass tables (`amino_acid_masses.csv`).

### 2. Lab 2 — Pairwise Sequence Alignment
* Performs custom **Global (Needleman–Wunsch)** and **Local (Smith–Waterman)** pairwise sequence alignment with configurable match, mismatch, and gap penalties.

### 3. Assignment 1 — Are Well-Connected Proteins Well Conserved?
Investigates whether proteins with higher network centrality in human protein–protein interaction (PPI) networks exhibit higher evolutionary sequence conservation across species:
* **Data Retrieval & Offline Caching (Task 1):** Fetches high-confidence human PPI partners (`combined score >= 0.7`) from **STRING** and reviewed cross-species orthologs (*Human, Mouse, Rat, Bovine, Chicken, African clawed frog, Zebrafish, Fruit fly*; `<= 1,000` residues) from **UniProtKB**, caching all responses locally with retrieval timestamps for offline execution.
* **Custom MSA & Conservation Scoring (Task 2):** Aligns orthologous protein families using a custom pairwise aligner and computes per-column Shannon entropy (in bits, ignoring gaps) and normalized family conservation scores (`log2(20) - H` across columns with `<= 50%` gaps).
* **Network & Centrality Analysis (Task 3):** Builds the 21-protein interaction subnetwork with **NetworkX** and computes **Degree, Betweenness, Closeness, Eigenvector, and PageRank** centralities.
* **Interactive Visualization & Statistical Analysis (Task 5):** Displays the PPI table, network graph, centrality rankings, per-column MSA conservation profiles, scatter plots, and **Spearman rank correlation** across all five centrality metrics.

### 4. Lab 3 — Sequence Matching
* **Genome:** downloads a genome from NCBI by accession and shows its description, length and GC content.
* **Matching:** matches uploaded FASTQ reads on both strands with a naive or Boyer–Moore (bad character rule) algorithm written from scratch, with timings and a view of each read under the genome.
* **Report:** match counts and percentages, execution times and a per-read CSV download.

---

## 📁 Repository Structure

```text
Assignment-1-Bioinformatics-II/
├── pmf_app/
│   ├── app.py                   # Main multipage Streamlit entry point
│   ├── pmf_engine.py            # Lab 1 PMF digestion & matching engine
│   ├── alignment_engine.py      # Lab 2 & custom pairwise alignment logic
│   ├── matching_engine.py       # Sequence Matching: naive, Boyer–Moore, FASTQ parsing
│   ├── matching_page.py         # Sequence Matching page (Genome, Matching, Report tabs)
│   ├── amino_acid_masses.csv    # Monoisotopic/average residue mass reference
│   ├── candidates.fasta         # Candidate protein sequences for Lab 1
│   ├── requirements.txt         # Python dependencies
│   └── data/                    # Cached STRING & UniProt JSON/CSV files (offline mode)
├── .gitignore                   # Excludes __pycache__ and temporary files
└── README.md                    # Project documentation
```

---

## 🚀 Setup & Local Installation

### 1. Clone the Repository
```bash
git clone https://github.com/eigona/Assignment-1-Bioinformatics-II.git
cd Assignment-1-Bioinformatics-II
```

### 2. Install Dependencies
Ensure you have Python 3.10+ installed, then install the required libraries:
```bash
pip install -r pmf_app/requirements.txt
```
*(Or install core packages directly:)*
```bash
pip install streamlit pandas numpy requests networkx scipy matplotlib altair biopython
```

### 3. Run the Streamlit App
From the repository root folder, launch the app:
```bash
streamlit run pmf_app/app.py
```
Use the **SECB3103** sidebar menu on the left to switch between **Lab 1 & Lab 2**, **PMF Protein Identification**, **Assignment 1** and **Sequence Matching**. Sequence Matching needs an internet connection to download genomes from NCBI.

---

## 🛠️ Tech Stack
* **Frontend & App Framework:** Streamlit
* **Data Handling & Statistics:** Pandas, NumPy, SciPy
* **Network Analysis & Visualization:** NetworkX, Matplotlib
* **APIs:** STRING REST API (v12), UniProtKB REST API, NCBI E-utilities

---

## 👤 Author
**Mohamad Farhan Bin Mohamad Hariri**  
Course: SECB3103 Bioinformatics II (2026/2027-01)

# Bioinformatics II — Course App & Assignments (SECB3103)

**Student:** Fakhira Anisa bt Mohd Radzi 
**Course:** SECB3103 Bioinformatics II  
**Seed Protein (Assignment 1):** CDK2  

This repository contains the integrated Streamlit application combining all course labs and assignments into a single multi-tab dashboard.

---

## 📋 Features & Pages

### 1. Lab 1 & Lab 2
* **Lab 1: Protein Retrieval & Basic Analysis**
  * Retrieves protein sequence records from NCBI (via `Bio.Entrez`) using a UniProt/NCBI ID.
  * Calculates sequence length, amino acid composition, molecular weight, and isoelectric point (`Bio.SeqUtils.ProtParam`).
* **Lab 2: Pairwise Sequence Alignment (From Scratch)**
  * **Global Alignment:** Needleman–Wunsch algorithm.
  * **Local Alignment:** Smith–Waterman algorithm.
  * Customizable match, mismatch, and gap penalties.
  * Visual score matrix with highlighted backtrace path.

### 2. Assignment 1: Conservation & Connectivity
Investigates the question: **Are well-connected proteins well conserved?**
* **Task 1 (Data Pipeline):** Retrieves STRING interaction partners (score ≥ 0.7) for **CDK2**, filters partners using UniProt (reviewed entries in ≥ 3 target species, human length ≤ 1000 aa), and caches all responses locally in `data/`.
* **Task 2 (Alignment & Conservation):** Custom Centre-Star Multiple Sequence Alignment, Sum-of-Pairs score, Shannon column entropy, and mean conservation scoring (`log₂(20) - entropy`).
* **Task 3 (Network Analysis):** Builds a NetworkX graph of the 21 proteins and computes Degree, Betweenness, Closeness, Eigenvector, and PageRank centralities.
* **Task 5 (Interactive UI):**
  * PPI interaction table, node/edge counts, and network graph visualization.
  * Centrality measures table.
  * Per-family MSA viewer and per-column conservation bar chart.
  * Scatter plot and Spearman correlation table across all 5 centrality measures with interpretation.

### 3. Lab: Sequence Matching
* **Tab 1 · Genome:** Fetches genome sequences from NCBI (`NC_001416.1` Lambda or `NC_001422.1` phiX174) via `efetch`, displays description, length, and GC content in `st.session_state`.
* **Tab 2 · Matching:** Uploads FASTQ/TXT reads (`lambda_sim_reads.txt` / `.fastq`), matches each read on both forward and reverse-complement strands using custom **Naive** and **Boyer–Moore** algorithms, and visualizes read alignment against the genome.
* **Tab 3 · Report:** Summarizes match/unmatch counts, strand distribution, execution times, and allows CSV export.

---

## 📁 Repository Structure

```text
.
├── A1-app.py                  # Main Streamlit entry point (integrates all tabs)
├── lab1-FAKHIRA_ANISA.py      # Lab 1: Protein retrieval & analysis
├── lab2-FAKHIRA_ANISA.py      # Lab 2: Pairwise sequence alignment
├── task1_data.py              # Assignment 1: STRING & UniProt data pipeline
├── task2_alignment.py         # Assignment 1: Custom MSA & conservation algorithms
├── task3_network.py           # Assignment 1: NetworkX centrality calculations
├── sequence_matching.py       # Lab: Genome fetch, Naive & Boyer-Moore matching
├── data/                      # Cached offline data for Assignment 1
│   ├── families.json
│   ├── network.csv
│   └── ppi_partners.csv
├── requirements.txt           # Python dependencies
└── README.md

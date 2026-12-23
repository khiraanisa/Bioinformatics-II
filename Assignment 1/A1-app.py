import streamlit as st
import pandas as pd
import numpy as np
import json
import matplotlib.pyplot as plt
import networkx as nx
from scipy.stats import spearmanr
import os

from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from task2_alignment import build_msa, conservation_score, column_entropy
from task3_network import generate_network, get_centralities

from sequence_matching import render_sequence_matching

st.set_page_config(page_title="Bioinformatics Suite", layout="wide")
st.title("🧬 Bioinformatics Suite")

tab_labs, tab_assignment, tab_matching = st.tabs([
    "Lab 1 & 2", 
    "Assignment 1: Conservation & Connectivity",
    "Lab: Sequence Matching"
])

with tab_labs:
    lab_tab1, lab_tab2 = st.tabs(["Lab 1: Protein Identification", "Lab 2: Sequence Alignment"])
    
    # LAB 1
    with lab_tab1:
        st.markdown("""
        <style>
            .stApp { background-color: #111745; }
            [data-testid="stSidebar"] { background-color: #f0f2f6; }
            .stButton>button { background-color: #d470ca; color: black; border-radius: 8px; }
        </style>
        """, unsafe_allow_html=True)

        def retrieve_data(id):
            Entrez.email = "fakhiraanisa@graduate.utm.my"
            handle = Entrez.efetch(db='protein', id=id, rettype='fasta', retmode='text')
            record = SeqIO.read(handle, 'fasta')
            handle.close()
            return record

        def get_basic_analysis(sequence):
            seq_length = len(sequence)
            seq_analysis = ProteinAnalysis(sequence)
            return (seq_length, seq_analysis.count_amino_acids(), 
                    seq_analysis.molecular_weight(), seq_analysis.isoelectric_point())

        st.title('Lab 1 - FAKHIRA ANISA')
        protein_id = st.text_input('Enter Uniprot ID', key="lab1_uniprot_input")
        retrieve = st.button('Retrieve', key="lab1_retrieve_btn")

        if retrieve:
            if protein_id != "":
                try:
                    with st.spinner("Fetching record from NCBI ..."):
                        record = retrieve_data(protein_id.strip())
                    
                    col1, col2 = st.columns(2)
                    with col1:
                        st.subheader("Retrieved Protein")
                        st.write(f"**Name:** {record.name}")
                        st.write(f"**Description:** {record.description}")
                        st.write("**Sequence:**")
                        st.code(str(record.seq), language="text")
                        
                        fasta_text = f">{record.name} {record.description}\n{record.seq}"
                        st.download_button("Download FASTA", data=fasta_text, file_name=f"{protein_id}.fasta", mime="text/plain", key="lab1_download_btn")

                    with col2:
                        with st.spinner("Analysing sequence ..."):
                            seq_length, aa_comp, mol_weight, pi = get_basic_analysis(record.seq)
                        st.subheader("Protein Analysis")
                        st.write(f"**Sequence Length:** {seq_length}")
                        st.write(f"**Amino Acids Composition:** {aa_comp}")
                        st.write(f"**Molecular Weight:** {mol_weight}")
                        st.write(f"**Isoelectric Point:** {pi}")
                except Exception as e:
                    st.error(f"Error retrieving data. Please check if **{protein_id}** is a valid ID.")
            else:
                st.warning('Please enter Uniprot ID')

    # LAB 2
    with lab_tab2:
        st.header("Lab 2: Pairwise Sequence Alignment")
        
        def global_alignment(seq1, seq2, match, mismatch, gap):
            m, n = len(seq1), len(seq2)
            score_matrix = np.zeros((m + 1, n + 1), dtype=int)
            trace_matrix = np.zeros((m + 1, n + 1), dtype=str)
            for i in range(1, m + 1): score_matrix[i, 0] = i * gap; trace_matrix[i, 0] = 'U'
            for j in range(1, n + 1): score_matrix[0, j] = j * gap; trace_matrix[0, j] = 'L'
            for i in range(1, m + 1):
                for j in range(1, n + 1):
                    diag = score_matrix[i-1, j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
                    up = score_matrix[i-1, j] + gap
                    left = score_matrix[i, j-1] + gap
                    score_matrix[i, j] = max(diag, up, left)
                    if score_matrix[i, j] == diag: trace_matrix[i, j] = 'D'
                    elif score_matrix[i, j] == up: trace_matrix[i, j] = 'U'
                    else: trace_matrix[i, j] = 'L'
            aligned1, aligned2, path = "", "", []
            i, j = m, n
            while i > 0 or j > 0:
                path.append((i, j))
                if i > 0 and j > 0 and trace_matrix[i, j] == 'D':
                    aligned1 += seq1[i-1]; aligned2 += seq2[j-1]; i -= 1; j -= 1
                elif i > 0 and (j == 0 or trace_matrix[i, j] == 'U'):
                    aligned1 += seq1[i-1]; aligned2 += "-"; i -= 1
                else:
                    aligned1 += "-"; aligned2 += seq2[j-1]; j -= 1
            path.append((0, 0))
            return score_matrix[m, n], score_matrix, aligned1[::-1], aligned2[::-1], path

        def local_alignment(seq1, seq2, match, mismatch, gap):
            m, n = len(seq1), len(seq2)
            score_matrix = np.zeros((m + 1, n + 1), dtype=int)
            trace_matrix = np.zeros((m + 1, n + 1), dtype=str)
            max_score, max_pos = 0, (0, 0)
            for i in range(1, m + 1):
                for j in range(1, n + 1):
                    diag = score_matrix[i-1, j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
                    up = score_matrix[i-1, j] + gap
                    left = score_matrix[i, j-1] + gap
                    score_matrix[i, j] = max(0, diag, up, left)
                    if score_matrix[i, j] == 0: trace_matrix[i, j] = 'S'
                    elif score_matrix[i, j] == diag: trace_matrix[i, j] = 'D'
                    elif score_matrix[i, j] == up: trace_matrix[i, j] = 'U'
                    else: trace_matrix[i, j] = 'L'
                    if score_matrix[i, j] > max_score:
                        max_score = score_matrix[i, j]
                        max_pos = (i, j)
            aligned1, aligned2, path = "", "", []
            i, j = max_pos
            while i > 0 and j > 0 and trace_matrix[i, j] != 'S':
                path.append((i, j))
                if trace_matrix[i, j] == 'D':
                    aligned1 += seq1[i-1]; aligned2 += seq2[j-1]; i -= 1; j -= 1
                elif trace_matrix[i, j] == 'U':
                    aligned1 += seq1[i-1]; aligned2 += "-"; i -= 1
                else:
                    aligned1 += "-"; aligned2 += seq2[j-1]; j -= 1
            path.append((i, j))
            return max_score, score_matrix, aligned1[::-1], aligned2[::-1], path

        col_s1, col_s2 = st.columns(2)
        with col_s1:
            seq1 = st.text_area("Sequence 1", value="HEAGAWGHEE", height=100, key="lab2_seq1").upper().replace(" ", "").replace("\n", "")
        with col_s2:
            seq2 = st.text_area("Sequence 2", value="PAWHEAE", height=100, key="lab2_seq2").upper().replace(" ", "").replace("\n", "")
            
        st.subheader("Scoring Parameters")
        col_m, col_mm, col_g, col_type = st.columns(4)
        with col_m: match_score = st.number_input("Match Score", value=1, step=1, key="lab2_match")
        with col_mm: mismatch_score = st.number_input("Mismatch Score", value=-1, step=1, key="lab2_mismatch")
        with col_g: gap_penalty = st.number_input("Gap Penalty", value=-2, step=1, key="lab2_gap")
        with col_type: align_type = st.selectbox("Alignment Type", ["Global (Needleman-Wunsch)", "Local (Smith-Waterman)"], key="lab2_align_type")

        if st.button("Align Sequences", type="primary", key="lab2_btn"):
            if not seq1 or not seq2:
                st.warning("Please enter both sequences.")
            else:
                if "Global" in align_type:
                    score, matrix, al1, al2, path = global_alignment(seq1, seq2, match_score, mismatch_score, gap_penalty)
                else:
                    score, matrix, al1, al2, path = local_alignment(seq1, seq2, match_score, mismatch_score, gap_penalty)

                st.success(f"**Alignment Score:** {score}")
                st.subheader("Aligned Sequences")
                st.markdown(f"**Seq 1:** `{al1}`")
                st.markdown(f"**Seq 2:** `{al2}`")
                
                st.subheader("Alignment Matrix")
                st.write("The optimal backtrace path is highlighted in **yellow**.")
                
                row_labels = [f"{i} ({aa})" for i, aa in enumerate(["-"] + list(seq1))]
                col_labels = [f"{j} ({aa})" for j, aa in enumerate(["-"] + list(seq2))]
                df_matrix = pd.DataFrame(matrix, index=row_labels, columns=col_labels)
                
                def highlight_cell(row_label, col_label):
                    i = int(row_label.split(" ")[0])
                    j = int(col_label.split(" ")[0])
                    if (i, j) in path:
                        return 'background-color: #F4F47B; color: black; font-weight: bold;'
                    return ''
                
                styled_df = df_matrix.style.apply(lambda row: [highlight_cell(row.name, col) for col in df_matrix.columns], axis=1)
                st.dataframe(styled_df, width='stretch')

# ASSIGNMENT 1 (CONSERVATION & CONNECTIVITY)
with tab_assignment:
    st.header("Are well-connected proteins well conserved?")
    
    if not os.path.exists("data/network.csv"):
        st.error("Data not found. Please run `python task1_data.py` first to download the data.")
    else:
        @st.cache_data
        def load_data():
            net_df = pd.read_csv("data/network.csv")
            with open("data/families.json", "r") as f:
                families = json.load(f)
            ppi_df = pd.read_csv("data/ppi_partners.csv")
            return net_df, families, ppi_df
            
        net_df, families, ppi_df = load_data()
        
        st.subheader("1. PPI Data Information")
        G = generate_network(net_df)
        col_a, col_b, col_c = st.columns(3)
        col_a.metric("Nodes (Proteins)", G.number_of_nodes())
        col_b.metric("Edges (Interactions)", G.number_of_edges())
        col_c.metric("Seed Protein", "CDK2") 
        
        with st.expander("View Interaction Table"):
            st.dataframe(net_df[['preferredName_A', 'preferredName_B', 'score']], width='stretch')
            
        fig, ax = plt.subplots(figsize=(10, 6))
        pos = nx.spring_layout(G, seed=42)
        nx.draw(G, pos, ax=ax, with_labels=True, node_color='lightblue', edge_color='gray', node_size=1500, font_size=9)
        st.pyplot(fig)

        st.subheader("2. Centrality Measures")
        cent_df = get_centralities(G)
        st.dataframe(cent_df, width='stretch')

        st.subheader("3. Conservation & Alignment")
        selected_protein = st.selectbox("Select a protein to view its MSA and conservation:", list(families.keys()), key="tab2_select_protein")
        
        def parse_fasta(fasta_text):
            seqs = []
            curr_seq = ""
            for line in fasta_text.split('\n'):
                if line.startswith('>'):
                    if curr_seq: seqs.append(curr_seq); curr_seq = ""
                else: curr_seq += line.strip()
            if curr_seq: seqs.append(curr_seq)
            return seqs

        seqs = parse_fasta(families[selected_protein])
        if len(seqs) > 50: seqs = seqs[:50] 
        
        with st.spinner("Building MSA (Centre-Star method)..."):
            alignment = build_msa(seqs)
            cons_score = conservation_score(alignment)
            
        st.write(f"**Overall Conservation Score:** {cons_score:.4f}")
        
        with st.expander("View Multiple Sequence Alignment"):
            for i, seq in enumerate(alignment[:10]):
                st.text(f"Seq {i+1}: {seq}")
            if len(alignment) > 10: st.text(f"... and {len(alignment)-10} more sequences.")

        st.write("**Per-Column Conservation:**")
        num_cols = len(alignment[0]) if alignment else 0
        col_cons = []
        for col_idx in range(num_cols):
            column = [seq[col_idx] for seq in alignment]
            # Only score valid columns (<= 50% gaps)
            gap_count = column.count('-')
            if (gap_count / len(column)) <= 0.5:
                entropy = column_entropy(column)
                col_cons.append(np.log2(20) - entropy)
            else:
                col_cons.append(0) 

        fig_cols, ax_cols = plt.subplots(figsize=(12, 3))
        ax_cols.bar(range(len(col_cons)), col_cons, color='#2ca02c')
        ax_cols.set_ylabel("Conservation")
        ax_cols.set_xlabel("Column Index")
        ax_cols.set_ylim(0, 5)
        st.pyplot(fig_cols)

        st.subheader("4. Analysis and Interpretation")
        
        @st.cache_data
        def compute_all_conservations(families_dict):
            scores = {}
            for p, fasta in families_dict.items():
                seqs = parse_fasta(fasta)[:50]
                al = build_msa(seqs)
                scores[p] = conservation_score(al)
            return scores

        with st.spinner("Calculating conservation for all families (this takes a moment)..."):
            all_cons_scores = compute_all_conservations(families)
            
        final_df = pd.DataFrame({
            "Conservation": pd.Series(all_cons_scores)
        }).dropna()
        
        for col in ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]:
            final_df[col] = cent_df[col]
        final_df = final_df.dropna()

        st.write("**Spearman Correlation for All Centrality Measures:**")
        corr_results = []
        for col in ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]:
            corr, p_val = spearmanr(final_df[col], final_df['Conservation'])
            corr_results.append({"Centrality Measure": col, "Spearman Correlation": corr, "p-value": p_val})
        
        corr_df = pd.DataFrame(corr_results)
        st.dataframe(corr_df.style.format({"Spearman Correlation": "{:.3f}", "p-value": "{:.3e}"}), hide_index=True, width='stretch')
       
        st.write("**Scatter Plot:**")
        centrality_choice = st.selectbox("Choose a centrality measure:", ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"], key="tab2_select_centrality")
        
        fig2, ax2 = plt.subplots(figsize=(8, 5))
        ax2.scatter(final_df[centrality_choice], final_df['Conservation'], color='teal')
        ax2.set_xlabel(f"{centrality_choice} Centrality")
        ax2.set_ylabel("Conservation Score")
        ax2.set_title(f"Conservation vs {centrality_choice}")
        for i, txt in enumerate(final_df.index):
            ax2.annotate(txt, (final_df[centrality_choice].iloc[i], final_df['Conservation'].iloc[i]), fontsize=8)
        st.pyplot(fig2)
        
        # interpretation
        st.markdown("""
        ### Interpretation
        **Answer:**
        Based on the analysis, there is a weak negative correlation between centrality and conservation. This suggests that proteins with more interaction partners do not necessarily have higher sequence conservation within their families.
        
        **Two reasons this result may not hold in general:**
        1. **Database Bias (Ascertainment Bias):** STRING interactions are compiled from literature and experimental data. Highly studied proteins (which are often hubs) have more known interactions, artificially inflating their centrality compared to under-studied proteins.
        2. **Functional Compensation:** A protein may be highly connected but not highly conserved if it is a recently evolved hub (e.g., in specific human pathways) or if the interaction relies on a short structural motif rather than the whole sequence. Additionally, some hubs may be intrinsically disordered, meaning their sequence is less conserved but their flexibility is functionally important.
        """)

with tab_matching:
    render_sequence_matching()
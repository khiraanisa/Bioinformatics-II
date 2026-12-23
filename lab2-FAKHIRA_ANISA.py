import streamlit as st
import pandas as pd
import numpy as np
import os
import re

st.set_page_config(page_title="Bioinformatics Lab Suite", layout="wide")
st.title("🧬 Bioinformatics II Lab")

tab1, tab2 = st.tabs(["Lab 1: Protein Identification", "Lab 2: Sequence Alignment"])

with tab1:
    lab1_filename = "lab1-FAKHIRA_ANISA.py" 
    
    if os.path.exists(lab1_filename):
        with open(lab1_filename, "r") as f:
            lab1_code = f.read()
        
        lab1_code = re.sub(r'st\.set_page_config\([^)]*\)', '', lab1_code)
        
        exec(lab1_code)
    else:
        st.error(f"Could not find {lab1_filename}. Please ensure it is in the same folder.")

# Lab 2
with tab2:
    st.header("Lab 2: Pairwise Sequence Alignment")
    
    def global_alignment(seq1, seq2, match, mismatch, gap):
        """Needleman-Wunsch Algorithm"""
        m, n = len(seq1), len(seq2)
        score_matrix = np.zeros((m + 1, n + 1), dtype=int)
        trace_matrix = np.zeros((m + 1, n + 1), dtype=str)

        for i in range(1, m + 1):
            score_matrix[i, 0] = i * gap
            trace_matrix[i, 0] = 'U'
        for j in range(1, n + 1):
            score_matrix[0, j] = j * gap
            trace_matrix[0, j] = 'L'

        for i in range(1, m + 1):
            for j in range(1, n + 1):
                diag = score_matrix[i-1, j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
                up = score_matrix[i-1, j] + gap
                left = score_matrix[i, j-1] + gap
                score_matrix[i, j] = max(diag, up, left)
                
                if score_matrix[i, j] == diag: trace_matrix[i, j] = 'D'
                elif score_matrix[i, j] == up: trace_matrix[i, j] = 'U'
                else: trace_matrix[i, j] = 'L'

        aligned1, aligned2 = "", ""
        path = []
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
        """Smith-Waterman Algorithm"""
        m, n = len(seq1), len(seq2)
        score_matrix = np.zeros((m + 1, n + 1), dtype=int)
        trace_matrix = np.zeros((m + 1, n + 1), dtype=str)
        max_score = 0
        max_pos = (0, 0)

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

        aligned1, aligned2 = "", ""
        path = []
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

        # UI
    col_s1, col_s2 = st.columns(2)
    with col_s1:
        seq1 = st.text_area("Sequence 1", value="HEAGAWGHEE", height=100, key="lab2_seq1").upper().replace(" ", "").replace("\n", "")
    with col_s2:
        seq2 = st.text_area("Sequence 2", value="PAWHEAE", height=100, key="lab2_seq2").upper().replace(" ", "").replace("\n", "")
        
    st.subheader("Scoring Parameters")
    col_m, col_mm, col_g, col_type = st.columns(4)
    with col_m:
        match_score = st.number_input("Match Score", value=1, step=1, key="lab2_match")
    with col_mm:
        mismatch_score = st.number_input("Mismatch Score", value=-1, step=1, key="lab2_mismatch")
    with col_g:
        gap_penalty = st.number_input("Gap Penalty", value=-2, step=1, key="lab2_gap")
    with col_type:
        align_type = st.selectbox("Alignment Type", ["Global (Needleman-Wunsch)", "Local (Smith-Waterman)"], key="lab2_align_type")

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
            
            # Highlight path
            def highlight_cell(row_label, col_label):
                i = int(row_label.split(" ")[0])
                j = int(col_label.split(" ")[0])
                if (i, j) in path:
                    return 'background-color: #F4F47B; color: black; font-weight: bold;'
                return ''
            
            styled_df = df_matrix.style.apply(
                lambda row: [highlight_cell(row.name, col) for col in df_matrix.columns], 
                axis=1
            )
            st.dataframe(styled_df, use_container_width=True)
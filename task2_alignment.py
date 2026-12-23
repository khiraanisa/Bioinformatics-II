import math
import numpy as np

def pairwise_align(seq1, seq2, match=2, mismatch=-1, gap=-2):
    m, n = len(seq1), len(seq2)
    score = np.zeros((m+1, n+1), dtype=int)
    trace = np.zeros((m+1, n+1), dtype=str)
    
    for i in range(1, m+1): score[i,0] = i*gap; trace[i,0] = 'U'
    for j in range(1, n+1): score[0,j] = j*gap; trace[0,j] = 'L'
        
    for i in range(1, m+1):
        for j in range(1, n+1):
            diag = score[i-1,j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            up = score[i-1,j] + gap
            left = score[i,j-1] + gap
            score[i,j] = max(diag, up, left)
            trace[i,j] = 'D' if score[i,j] == diag else ('U' if score[i,j] == up else 'L')
            
    al1, al2 = "", ""
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0 and trace[i,j] == 'D': al1 += seq1[i-1]; al2 += seq2[j-1]; i-=1; j-=1
        elif i > 0 and (j == 0 or trace[i,j] == 'U'): al1 += seq1[i-1]; al2 += "-"; i-=1
        else: al1 += "-"; al2 += seq2[j-1]; j-=1
    return score[m,n], al1[::-1], al2[::-1]

def build_msa(sequences):
    if len(sequences) <= 1: return sequences
    
    best_center_idx = 0
    max_total_score = -1
    
    for i in range(len(sequences)):
        total_score = 0
        for j in range(len(sequences)):
            if i != j:
                s, _, _ = pairwise_align(sequences[i], sequences[j])
                total_score += s
        if total_score > max_total_score:
            max_total_score = total_score
            best_center_idx = i
            
    center = sequences[best_center_idx]
    aligned = []
    
    for i, seq in enumerate(sequences):
        if i == best_center_idx:
            aligned.append(center)
        else:
            _, al_center, al_seq = pairwise_align(center, seq)
            aligned.append(al_seq)
            
    max_len = max(len(s) for s in aligned) if aligned else 0
    aligned = [s.ljust(max_len, '-') for s in aligned]
            
    return aligned

def sp_score(alignment):
    total_score = 0
    max_len = max((len(s) for s in alignment), default=0)
    alignment = [s.ljust(max_len, '-') for s in alignment]
    
    for i in range(len(alignment)):
        for j in range(i+1, len(alignment)):
            for c1, c2 in zip(alignment[i], alignment[j]):
                if c1 == '-' or c2 == '-': total_score -= 2
                elif c1 == c2: total_score += 2
                else: total_score -= 1
    return total_score

def column_entropy(column):
    valid_residues = [aa for aa in column if aa != '-']
    if not valid_residues: return 0
    
    counts = {}
    for aa in valid_residues: counts[aa] = counts.get(aa, 0) + 1
        
    entropy = 0
    total = len(valid_residues)
    for count in counts.values():
        p = count / total
        entropy -= p * math.log2(p)
    return entropy

def conservation_score(alignment):
    if not alignment or len(alignment) == 0: return 0
    
    str_alignment = [str(s) for s in alignment]
    max_len = max((len(s) for s in str_alignment), default=0)
    if max_len == 0: return 0
    
    padded_alignment = [s.ljust(max_len, '-') for s in str_alignment]
    valid_columns_scores = []
    
    for col_idx in range(max_len):
        column = [seq[col_idx] for seq in padded_alignment]
        gap_count = column.count('-')
        
        if (gap_count / len(column)) <= 0.5:
            entropy = column_entropy(column)
            valid_columns_scores.append(math.log2(20) - entropy)
            
    return np.mean(valid_columns_scores) if valid_columns_scores else 0
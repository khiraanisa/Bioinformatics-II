import streamlit as st
import pandas as pd
import requests
import time

# =====================================================================
# CORE FUNCTIONS (Required by Lab)
# =====================================================================

def fetch_genome(accession):
    """Fetch genome FASTA from NCBI and return (description, sequence)."""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text"
    }
    response = requests.get(url, params=params, timeout=30)
    response.raise_for_status()
    text = response.text.strip()
    
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f"Invalid accession or no genome found for '{accession}'.")
    
    description = lines[0][1:].strip()
    sequence = "".join(lines[1:]).upper().replace(" ", "")
    return description, sequence


def revcomp(seq):
    """Return reverse complement of a DNA sequence."""
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(table)[::-1]


def naive(p, t):
    """Naive pattern matching. Returns list of 0-based offsets."""
    m, n = len(p), len(t)
    offsets = []
    if m == 0 or m > n:
        return offsets
    for i in range(n - m + 1):
        j = 0
        while j < m and t[i + j] == p[j]:
            j += 1
        if j == m:
            offsets.append(i)
    return offsets


def boyer_moore(p, t):
    """Boyer-Moore (bad character rule). Returns list of 0-based offsets."""
    m, n = len(p), len(t)
    offsets = []
    if m == 0 or m > n:
        return offsets

    # Bad character table: last occurrence of each char in pattern
    last = {}
    for i, ch in enumerate(p):
        last[ch] = i

    s = 0
    while s <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[s + j]:
            j -= 1
        if j < 0:
            offsets.append(s)
            s += 1  # allow overlapping matches
        else:
            bad_char = t[s + j]
            shift = max(1, j - last.get(bad_char, -1))
            s += shift
    return offsets


def parse_fastq(uploaded_file, max_reads):
    """Parse first max_reads from uploaded FASTQ/TXT file (4 lines per read)."""
    content = uploaded_file.getvalue().decode("utf-8", errors="ignore")
    lines = [line.strip() for line in content.splitlines() if line.strip()]
    reads = []
    for i in range(0, len(lines) - 3, 4):
        if len(reads) >= max_reads:
            break
        header = lines[i]
        seq = lines[i + 1].upper()
        name = header[1:].split()[0] if header.startswith("@") else header.split()[0]
        reads.append((name, seq))
    return reads


def match_read_both_strands(read_seq, genome, algo_func):
    """Match read as-is (forward) and reverse complement (reverse)."""
    fwd = algo_func(read_seq, genome)
    rev = algo_func(revcomp(read_seq), genome)
    return fwd, rev


# =====================================================================
# STREAMLIT UI
# =====================================================================

def render_sequence_matching():
    st.header("Lab: Sequence Matching")

    # Initialize session state
    if "genome_seq" not in st.session_state:
        st.session_state["genome_seq"] = None
    if "genome_desc" not in st.session_state:
        st.session_state["genome_desc"] = ""
    if "genome_acc" not in st.session_state:
        st.session_state["genome_acc"] = ""
    if "sm_results" not in st.session_state:
        st.session_state["sm_results"] = None

    tab1, tab2, tab3 = st.tabs(["Tab 1 · Genome", "Tab 2 · Matching", "Tab 3 · Report"])

    # =================================================================
    # TAB 1 · GENOME
    # =================================================================
    with tab1:
        st.subheader("1. Select or Enter Genome")
        
        col_a, col_b = st.columns([1, 1])
        with col_a:
            accession = st.text_input(
                "NCBI Accession", 
                value=st.session_state["genome_acc"] or "NC_001416.1",
                key="sm_acc_input"
            )
        with col_b:
            st.markdown("**Sample genomes:**")
            sample_choice = st.selectbox(
                "Quick select",
                ["None", "NC_001416.1 (Escherichia phage lambda)", "NC_001422.1 (Escherichia phage phiX174)"],
                key="sm_sample_select"
            )
            if sample_choice != "None":
                accession = sample_choice.split(" ")[0]
                st.session_state["sm_acc_input"] = accession

        if st.button("Fetch Genome", key="sm_fetch_btn", type="primary"):
            if not accession.strip():
                st.warning("Please enter an accession.")
            else:
                with st.spinner("Fetching genome from NCBI..."):
                    try:
                        desc, seq = fetch_genome(accession.strip())
                        st.session_state["genome_seq"] = seq
                        st.session_state["genome_desc"] = desc
                        st.session_state["genome_acc"] = accession.strip()
                        st.success("Genome fetched successfully.")
                    except Exception as e:
                        st.error(f"Error: {e}")
                        st.session_state["genome_seq"] = None

        # Display current genome info
        if st.session_state["genome_seq"]:
            seq = st.session_state["genome_seq"]
            desc = st.session_state["genome_desc"]
            acc = st.session_state["genome_acc"]
            
            gc_count = seq.count("G") + seq.count("C")
            gc_content = (gc_count / len(seq)) * 100 if len(seq) > 0 else 0

            st.markdown("---")
            st.write(f"**Accession:** `{acc}`")
            st.write(f"**Description:** {desc}")
            c1, c2, c3 = st.columns(3)
            c1.metric("Length (bp)", f"{len(seq):,}")
            c2.metric("GC Content (%)", f"{gc_content:.2f}%")
            c3.metric("Current Genome in Session", acc)
            
            with st.expander("Preview sequence (first 500 bp)"):
                st.code(seq[:500], language="text")
        else:
            st.info("No genome loaded yet. Click 'Fetch Genome' to begin.")

    # =================================================================
    # TAB 2 · MATCHING
    # =================================================================
    with tab2:
        st.subheader("2. Match Reads Against Genome")
        
        if not st.session_state["genome_seq"]:
            st.warning("Please load a genome in Tab 1 first.")
        else:
            genome = st.session_state["genome_seq"]
            
            uploaded_reads = st.file_uploader(
                "Upload reads file (FASTQ / TXT)", 
                type=["fastq", "fq", "txt"],
                key="sm_reads_upload"
            )
            
            col_num, col_algo = st.columns(2)
            with col_num:
                max_reads = st.number_input(
                    "How many reads to match?", 
                    min_value=1, max_value=15000, value=100, step=10,
                    key="sm_max_reads"
                )
            with col_algo:
                algo_choice = st.radio(
                    "Algorithm",
                    ["Naive", "Boyer-Moore", "Both"],
                    horizontal=True,
                    key="sm_algo_choice"
                )
            
            if st.button("Run Matching", key="sm_run_btn", type="primary"):
                if uploaded_reads is None:
                    st.warning("Please upload the reads file first.")
                else:
                    reads = parse_fastq(uploaded_reads, int(max_reads))
                    st.info(f"Loaded {len(reads)} reads.")
                    
                    results = {"reads": reads, "algo": algo_choice, "genome": genome, "acc": st.session_state["genome_acc"]}
                    
                    if algo_choice in ["Naive", "Both"]:
                        with st.spinner("Running Naive algorithm..."):
                            t0 = time.perf_counter()
                            naive_rows = []
                            for name, rseq in reads:
                                fwd, rev = match_read_both_strands(rseq, genome, naive)
                                if fwd:
                                    strand, offsets = "Forward", fwd
                                elif rev:
                                    strand, offsets = "Reverse", rev
                                else:
                                    strand, offsets = "None", []
                                naive_rows.append({
                                    "Read Name": name,
                                    "Read Seq": rseq,
                                    "Matched": "Yes" if offsets else "No",
                                    "Strand": strand,
                                    "Count": len(offsets),
                                    "Offsets": ",".join(map(str, offsets))
                                })
                            naive_time = time.perf_counter() - t0
                            results["naive"] = {"rows": naive_rows, "time": naive_time}
                    
                    if algo_choice in ["Boyer-Moore", "Both"]:
                        with st.spinner("Running Boyer-Moore algorithm..."):
                            t0 = time.perf_counter()
                            bm_rows = []
                            for name, rseq in reads:
                                fwd, rev = match_read_both_strands(rseq, genome, boyer_moore)
                                if fwd:
                                    strand, offsets = "Forward", fwd
                                elif rev:
                                    strand, offsets = "Reverse", rev
                                else:
                                    strand, offsets = "None", []
                                bm_rows.append({
                                    "Read Name": name,
                                    "Read Seq": rseq,
                                    "Matched": "Yes" if offsets else "No",
                                    "Strand": strand,
                                    "Count": len(offsets),
                                    "Offsets": ",".join(map(str, offsets))
                                })
                            bm_time = time.perf_counter() - t0
                            results["bm"] = {"rows": bm_rows, "time": bm_time}
                    
                    st.session_state["sm_results"] = results
                    
                    # Side-by-side results if Both
                    if algo_choice == "Both":
                        st.markdown("---")
                        c1, c2 = st.columns(2)
                        with c1:
                            st.subheader("Naive Results")
                            st.metric("Execution Time (s)", f"{results['naive']['time']:.4f}")
                            df_n = pd.DataFrame(results["naive"]["rows"])[["Read Name", "Matched", "Strand", "Count", "Offsets"]]
                            st.dataframe(df_n, width="stretch", key="sm_df_naive")
                        with c2:
                            st.subheader("Boyer-Moore Results")
                            st.metric("Execution Time (s)", f"{results['bm']['time']:.4f}")
                            df_b = pd.DataFrame(results["bm"]["rows"])[["Read Name", "Matched", "Strand", "Count", "Offsets"]]
                            st.dataframe(df_b, width="stretch", key="sm_df_bm")
                        
                        # Verify identical offsets
                        same = all(
                            r1["Offsets"] == r2["Offsets"] for r1, r2 in zip(results["naive"]["rows"], results["bm"]["rows"])
                        )
                        if same:
                            st.success("✅ Both algorithms returned identical offsets for all reads.")
                        else:
                            st.error("⚠️ Mismatch between Naive and Boyer-Moore offsets!")
                    else:
                        # Single algorithm display
                        key = "naive" if algo_choice == "Naive" else "bm"
                        st.markdown("---")
                        st.metric(f"{algo_choice} Execution Time (s)", f"{results[key]['time']:.4f}")
                        df_single = pd.DataFrame(results[key]["rows"])[["Read Name", "Matched", "Strand", "Count", "Offsets"]]
                        st.dataframe(df_single, width="stretch", key="sm_df_single")

                    # Visualization for one selected read
                    st.markdown("---")
                    st.subheader("Visualise One Read")
                    read_names = [r[0] for r in reads]
                    chosen_read = st.selectbox("Choose a read:", read_names, key="sm_vis_read")
                    
                    chosen_idx = read_names.index(chosen_read)
                    chosen_seq = reads[chosen_idx][1]
                    
                    # Get offsets from primary algorithm
                    primary_key = "naive" if algo_choice in ["Naive", "Both"] else "bm"
                    row = results[primary_key]["rows"][chosen_idx]
                    
                    if row["Matched"] == "Yes" and row["Offsets"]:
                        first_offset = int(row["Offsets"].split(",")[0])
                        matched_seq = chosen_seq if row["Strand"] == "Forward" else revcomp(chosen_seq)
                        
                        start = max(0, first_offset - 20)
                        end = min(len(genome), first_offset + len(matched_seq) + 20)
                        genome_window = genome[start:end]
                        
                        # Position of match within window
                        rel_start = first_offset - start
                        
                        st.write(f"**Read:** `{chosen_read}` ({row['Strand']} strand, offset {first_offset})")
                        st.markdown("**Genome context (match highlighted):**")
                        
                        # Build HTML display
                        before = genome_window[:rel_start]
                        match_part = genome_window[rel_start:rel_start+len(matched_seq)]
                        after = genome_window[rel_start+len(matched_seq):]
                        
                        html = f"""
                        <div style="font-family: monospace; font-size: 14px; line-height: 1.8; background: #1e1e1e; padding: 15px; border-radius: 6px; overflow-x: auto;">
                            <div><b>Genome:</b> <span>{before}</span><span style="background-color: #F4F47B; color: black; font-weight: bold; padding: 2px 0;">{match_part}</span><span>{after}</span></div>
                            <div><b>Read:&nbsp;&nbsp;</b> <span>{"&nbsp;" * len(before)}</span><span style="background-color: #4CAF50; color: white; font-weight: bold; padding: 2px 0;">{matched_seq}</span></div>
                        </div>
                        """
                        st.markdown(html, unsafe_allow_html=True)
                    else:
                        st.warning("This read does not match the current genome.")

    # =================================================================
    # TAB 3 · REPORT
    # =================================================================
    with tab3:
        st.subheader("3. Summary Report")
        
        results = st.session_state.get("sm_results")
        if results is None:
            st.info("Please run the matching in Tab 2 first.")
        else:
            reads = results["reads"]
            algo = results["algo"]
            acc = results["acc"]
            
            st.write(f"**Genome:** `{acc}`")
            st.write(f"**Number of reads:** {len(reads)}")
            st.write(f"**Algorithm used:** {algo}")
            
            primary_key = "naive" if algo in ["Naive", "Both"] else "bm"
            rows = results[primary_key]["rows"]
            df = pd.DataFrame(rows)
            
            total = len(df)
            matched_df = df[df["Matched"] == "Yes"]
            unmatched_df = df[df["Matched"] == "No"]
            fwd_df = matched_df[matched_df["Strand"] == "Forward"]
            rev_df = matched_df[matched_df["Strand"] == "Reverse"]
            
            matched_n = len(matched_df)
            unmatched_n = len(unmatched_df)
            fwd_n = len(fwd_df)
            rev_n = len(rev_df)
            
            matched_pct = (matched_n / total * 100) if total else 0
            unmatched_pct = (unmatched_n / total * 100) if total else 0
            fwd_pct = (fwd_n / total * 100) if total else 0
            rev_pct = (rev_n / total * 100) if total else 0
            
            st.markdown("---")
            c1, c2 = st.columns(2)
            c1.metric("Matched Reads", f"{matched_n} ({matched_pct:.1f}%)")
            c1.metric("Forward Strand", f"{fwd_n} ({fwd_pct:.1f}%)")
            
            c2.metric("Unmatched Reads", f"{unmatched_n} ({unmatched_pct:.1f}%)")
            c2.metric("Reverse Only", f"{rev_n} ({rev_pct:.1f}%)")
            
            st.markdown("---")
            st.write("**Execution Time:**")
            if "naive" in results:
                st.write(f"- Naive: **{results['naive']['time']:.4f} seconds**")
            if "bm" in results:
                st.write(f"- Boyer-Moore: **{results['bm']['time']:.4f} seconds**")
            
            st.markdown("---")
            st.write("**Per-Read Table:**")
            report_df = df[["Read Name", "Matched", "Strand", "Count", "Offsets"]].copy()
            st.dataframe(report_df, width="stretch", key="sm_report_df")
            
            csv_data = report_df.to_csv(index=False).encode("utf-8")
            st.download_button(
                "📥 Download Report as CSV",
                data=csv_data,
                file_name=f"sequence_matching_report_{acc}.csv",
                mime="text/csv",
                key="sm_download_csv"
            )
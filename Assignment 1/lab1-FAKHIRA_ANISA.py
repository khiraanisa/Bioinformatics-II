import streamlit as st
from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

st.markdown("""
<style>
    .stApp {
        background-color: #111745; 
    }
    
    [data-testid="stSidebar"] {
        background-color: #f0f2f6;
    }
    
    .stButton>button {
        background-color: #d470ca;
        color: black;
        border-radius: 8px;
    }
</style>
""", unsafe_allow_html=True)

# FUNCTIONS

def retrieve_data(id):
    Entrez.email = "fakhiraanisa@graduate.utm.my"
    
    # Fetch the record in FASTA format
    handle = Entrez.efetch(db='protein', id=id, rettype='fasta', retmode='text')
    
    record = SeqIO.read(handle, 'fasta')
    handle.close()
    
    return record


def get_basic_analysis(sequence):
    seq_length = len(sequence)
    
    seq_analysis = ProteinAnalysis(sequence)
    
    aa_composition = seq_analysis.count_amino_acids()
    
    mol_weight = seq_analysis.molecular_weight()
    
    isoelectric_point = seq_analysis.isoelectric_point()
    
    return seq_length, aa_composition, mol_weight, isoelectric_point


# STREAMLIT UI

st.title('Lab 1 - FAKHIRA ANISA')

# ADDED KEY HERE
protein_id = st.text_input('Enter Uniprot ID', key="lab1_uniprot_input")

# ADDED KEY HERE
retrieve = st.button('Retrieve', key="lab1_retrieve_btn")

if retrieve:
    if protein_id != "":
        try:
            with st.spinner("Fetching record from NCBI ..."):
                record = retrieve_data(protein_id.strip())
            
            col1, col2 = st.columns(2)
            
            with col1: # left column
                st.subheader("Retrieved Protein")
                st.write(f"**Name:** {record.name}")
                st.write(f"**Description:** {record.description}")
                st.write("**Sequence:**")

                st.code(str(record.seq), language="text")
                
                fasta_text = f">{record.name} {record.description}\n{record.seq}"
                
                st.download_button(
                    label="Download FASTA",
                    data=fasta_text,
                    file_name=f"{protein_id}.fasta",
                    mime="text/plain",
                    key="lab1_download_btn"
                )

            with col2: # right column
                with st.spinner("Analysing sequence ..."):
                    seq_length, aa_comp, mol_weight, pi = get_basic_analysis(record.seq)

                st.subheader("Protein Analysis")
                
                st.write(f"**Sequence Length:** {seq_length}")
                st.write(f"**Amino Acids Composition:** {aa_comp}")
                st.write(f"**Molecular Weight:** {mol_weight}")
                st.write(f"**Isoelectric Point:** {pi}")

        except Exception as e:
            st.error(f"Error retrieving data. Please check if **{protein_id}** is a valid ID.")
            st.info("Try: P04637 (Human p53)")

    else:
        st.warning('Please enter Uniprot ID')
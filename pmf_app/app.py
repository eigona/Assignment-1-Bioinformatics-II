import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from alignment_engine import global_alignment, local_alignment

# ==========================================
# LAB 1: Custom Functions
# ==========================================
def retrieve_data(uniprot_id):
    Entrez.email = "your_email@example.com"  # Replace with your email
    handle = Entrez.efetch(db="protein", id=uniprot_id, rettype="fasta", retmode="text")
    record = SeqIO.read(handle, "fasta")
    handle.close()
    return record


def get_basic_analysis(sequence):
    seq_str = str(sequence)
    seq_length = len(seq_str)
    seq_analysis = ProteinAnalysis(seq_str)
    aa_composition = seq_analysis.count_amino_acids()
    mol_weight = seq_analysis.molecular_weight()
    iso_point = seq_analysis.isoelectric_point()
    return seq_length, aa_composition, mol_weight, iso_point


# ==========================================
# STREAMLIT UI & SESSION STATE SETUP
# ==========================================
st.set_page_config(page_title="Bioinformatics Lab 1 & 2", layout="wide")

if "seq1_input" not in st.session_state:
    st.session_state["seq1_input"] = "ATGCGTAC"
if "seq2_input" not in st.session_state:
    st.session_state["seq2_input"] = "ATGACGTAC"

# ==========================================
# LAB 1 SECTION: Retrieval & Basic Analysis
# ==========================================
st.title("Lab 1 - MOHAMAD FARHAN BIN MOHAMAD HARIRI")

protein_id = st.text_input("Enter Uniprot ID", placeholder="e.g., P04637 or P99999")
retrieve = st.button("Retrieve")

if retrieve:
    if protein_id.strip() != "":
        try:
            record = retrieve_data(protein_id.strip())
            st.session_state["lab1_record"] = record
            st.session_state["lab1_analysis"] = get_basic_analysis(record.seq)
        except Exception as e:
            st.error(f"Failed to retrieve sequence for '{protein_id}': {e}")
    else:
        st.warning("Please enter Uniprot ID")

if "lab1_record" in st.session_state:
    record = st.session_state["lab1_record"]
    seq_len, aa_comp, mw, pi = st.session_state["lab1_analysis"]

    col_left, col_right = st.columns(2)

    with col_left:
        st.header("Retrieved Protein")
        st.write(f"**Name:** {record.name}")
        st.write(f"**Description:** {record.description}")
        st.write("**Sequence:**")
        st.code(str(record.seq), language=None)

        # Integration buttons to pass sequence to Lab 2
        btn_col1, btn_col2 = st.columns(2)
        with btn_col1:
            if st.button("Use as Sequence 1 in Lab 2"):
                st.session_state["seq1_input"] = str(record.seq)
                st.success("Loaded into Sequence 1 below!")
        with btn_col2:
            if st.button("Use as Sequence 2 in Lab 2"):
                st.session_state["seq2_input"] = str(record.seq)
                st.success("Loaded into Sequence 2 below!")

    with col_right:
        st.header("Basic Protein Analysis")
        st.write(f"**Sequence Length:** {seq_len}")
        st.write(f"**Amino Acids Composition:** {aa_comp}")
        st.write(f"**Molecular Weight:** {mw}")
        st.write(f"**Isoelectric Point:** {pi}")

# ==========================================
# LAB 2 SECTION: Pairwise Sequence Alignment
# ==========================================
st.divider()
st.title("Lab 2 - Pairwise Sequence Alignment")
st.write("Perform Global or Local alignment between two biological sequences.")

seq1 = st.text_area("Enter Sequence 1", key="seq1_input")
seq2 = st.text_area("Enter Sequence 2", key="seq2_input")

st.subheader("Alignment Settings")
alignment_type = st.selectbox(
    "Select Alignment Type",
    ["Global Alignment", "Local Alignment"]
)

col1, col2, col3 = st.columns(3)
with col1:
    match = st.number_input("Match Score", value=2)
with col2:
    mismatch = st.number_input("Mismatch Score", value=-1)
with col3:
    gap = st.number_input("Gap Penalty", value=-2)

if st.button("Perform Alignment"):
    clean_seq1 = "".join(seq1.split()).upper()
    clean_seq2 = "".join(seq2.split()).upper()

    if not clean_seq1 or not clean_seq2:
        st.error("Please enter both sequences.")
    else:
        if alignment_type == "Global Alignment":
            result = global_alignment(clean_seq1, clean_seq2, match, mismatch, gap)
        else:
            result = local_alignment(clean_seq1, clean_seq2, match, mismatch, gap)

        st.session_state["alignment_result"] = result
        st.session_state["alignment_seq1"] = clean_seq1
        st.session_state["alignment_seq2"] = clean_seq2

if "alignment_result" in st.session_state:
    result = st.session_state["alignment_result"]
    aligned_s1 = st.session_state["alignment_seq1"]
    aligned_s2 = st.session_state["alignment_seq2"]

    st.divider()
    st.subheader("Alignment Results")

    st.metric("Alignment Score", result["score"])

    st.write("### Aligned Sequences")
    st.code(result["aligned_seq1"] + "\n" + result["aligned_seq2"])

    st.write("### Scoring Matrix")
    row_labels = ["- (0)"] + [f"{char} ({i})" for i, char in enumerate(aligned_s1, start=1)]
    col_labels = ["- (0)"] + [f"{char} ({j})" for j, char in enumerate(aligned_s2, start=1)]

    matrix_df = pd.DataFrame(
        result["matrix"],
        index=row_labels,
        columns=col_labels
    )

    row_positions = {label: i for i, label in enumerate(row_labels)}
    path_cells = set(result["path"])

    def highlight_path(data):
        styles = []
        row_idx = row_positions[data.name]
        for col_idx in range(len(data)):
            if (row_idx, col_idx) in path_cells:
                styles.append("background-color: lightgreen; color: black")
            else:
                styles.append("")
        return styles

    styled_matrix = matrix_df.style.apply(highlight_path, axis=1)
    st.dataframe(styled_matrix, use_container_width=True)

    st.write("### Backtrace Path")
    st.write("Green cells represent the selected traceback path.")
    st.code(" → ".join(str(position) for position in result["path"]))
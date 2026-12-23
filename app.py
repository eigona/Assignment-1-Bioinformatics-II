import pandas as pd
import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from alignment_engine import global_alignment, local_alignment
from matching_page import render_matching_page

# ==========================================
# ADDED FROM 2ND CODE: imports for the PMF page and Assignment 1
# ==========================================
import html
from pathlib import Path

from conservation_page import render_conservation_page
from pmf_engine import (
    build_mass_index,
    digest_protein,
    fetch_uniprot_fasta,
    load_amino_acid_masses,
    parse_and_validate_peaks,
    parse_fasta,
    search_exhaustive,
    search_indexed,
    summarize_and_rank,
)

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
# ADDED FROM 2ND CODE: PMF Protein Identification page
# (residue masses are loaded only when this page is opened,
#  so Lab 1 & Lab 2 still work even if the CSV is missing)
# ==========================================
APP_DIR = Path(__file__).parent
DEFAULT_PEAKS = "748.31, 842.51, 910.51, 1179.60, 1350.68, 1515.62, 1632.77, 1913.02, 1931.92, 2211.10"


@st.cache_data
def load_residue_masses():
    return load_amino_acid_masses(APP_DIR / "amino_acid_masses.csv")


@st.cache_data
def load_bundled_candidates():
    text = (APP_DIR / "candidates.fasta").read_text(encoding="utf-8")
    return parse_fasta(text, load_residue_masses())


def render_pmf_page():
    try:
        residue_masses = load_residue_masses()
    except FileNotFoundError:
        st.error("Missing 'amino_acid_masses.csv' in the application directory.")
        return
    st.title("Peptide Mass Fingerprinting (PMF) Protein Identification")
    st.caption("SECB3103 Bioinformatics II — Evidence-Based Candidate Comparison")

    with st.sidebar:
        st.header("Search Parameters")
        tolerance = st.number_input(
            "Mass Tolerance (± Da)", min_value=0.001, max_value=10.0,
            value=0.50, step=0.05, format="%.3f",
        )
        max_missed = st.selectbox("Max Missed Cleavages", options=[0, 1, 2], index=1)
        search_mode = st.radio(
            "Search Strategy",
            ["Indexed (binary search)", "Exhaustive (compare all)"],
        )

    st.subheader("1. Observed peaks")
    peaks_text = st.text_area(
        "Observed [M+H]+ peaks (m/z) — separated by commas, spaces or new lines",
        value=DEFAULT_PEAKS, height=90,
    )

    st.subheader("2. Candidate proteins")
    source = st.radio(
        "Candidate source",
        ["Bundled candidates (candidates.fasta)", "Paste FASTA", "Fetch from UniProt"],
        horizontal=True,
    )

    proteins, errors = [], []
    try:
        if source.startswith("Bundled"):
            proteins = load_bundled_candidates()
        elif source == "Paste FASTA":
            fasta_text = st.text_area("FASTA records", height=160, placeholder=">sp|P02144|MYG_HUMAN ...\nMGLSDGEWQ...")
            if fasta_text.strip():
                proteins = parse_fasta(fasta_text, residue_masses)
        else:
            accs = st.text_input("UniProt accession(s), comma separated", value="P02144, P68871")
            if st.button("Fetch sequences"):
                fetched, errors = fetch_uniprot_fasta(accs.split(","), residue_masses)
                st.session_state["pmf_fetched"] = fetched
            proteins = st.session_state.get("pmf_fetched", [])
    except ValueError as exc:
        st.error(str(exc))
    for err in errors:
        st.warning(err)

    if proteins:
        st.caption(f"{len(proteins)} candidate protein(s) loaded: " + ", ".join(p.accession for p in proteins))

    if st.button("Identify protein", type="primary", disabled=not proteins):
        try:
            peaks, duplicates, rejected = parse_and_validate_peaks(peaks_text)
        except ValueError as exc:
            st.error(str(exc))
            return
        for note in duplicates:
            st.info(f"Duplicate peak: {note}")
        for note in rejected:
            st.warning(f"Rejected peak: {note}")
        if not peaks:
            st.error("No valid peaks to search.")
            return

        all_peptides = []
        for prot in proteins:
            all_peptides.extend(digest_protein(prot, residue_masses, max_missed))

        if search_mode.startswith("Indexed"):
            matches = search_indexed(peaks, build_mass_index(all_peptides), tolerance)
        else:
            matches = search_exhaustive(peaks, all_peptides, tolerance)

        st.session_state["pmf_result"] = {
            "summaries": summarize_and_rank(proteins, peaks, matches),
            "proteins": {p.accession: p for p in proteins},
            "n_peptides": len(all_peptides),
            "n_matches": len(matches),
            "tolerance": tolerance,
            "max_missed": max_missed,
            "mode": search_mode,
        }

    res = st.session_state.get("pmf_result")
    if not res:
        return

    st.divider()
    st.subheader("3. Results")
    summaries = res["summaries"]
    best = summaries[0]
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Top candidate", best["accession"])
    c2.metric("Matched peaks", f"{best['matched_peaks']} / {best['total_peaks']}")
    c3.metric("Sequence coverage", f"{best['coverage_pct']:.1f}%")
    c4.metric("Theoretical peptides", res["n_peptides"])
    if best["tied"]:
        st.warning("The top rank is tied between candidates — the evidence does not separate them.")
    st.caption(
        f"Strategy: {res['mode']} · tolerance ±{res['tolerance']} Da · "
        f"max missed cleavages {res['max_missed']} · {res['n_matches']} peak–peptide matches"
    )

    st.dataframe(
        pd.DataFrame([{
            "Rank": ("=" if s["tied"] else "") + str(s["rank"]),
            "Accession": s["accession"],
            "Protein": s["name"],
            "Version": s["version"],
            "Retrieved": s["retrieved_date"],
            "Length": s["length"],
            "Matched peaks": f"{s['matched_peaks']}/{s['total_peaks']} ({s['matched_pct']:.0f}%)",
            coverage_header(s): f"{s['coverage_pct']:.1f}%",
            "Ambiguous": "Yes" if s["ambiguous_assignments"] else "No",
        } for s in summaries]),
        width="stretch", hide_index=True,
    )

    st.subheader("Candidate details")
    chosen = st.selectbox("Inspect candidate", [s["accession"] for s in summaries])
    s = next(x for x in summaries if x["accession"] == chosen)
    prot = res["proteins"][chosen]

    if s["matches"]:
        st.write("**Peak → peptide assignments**")
        st.dataframe(
            pd.DataFrame([{
                "Peak": m.peak_id,
                "Observed m/z": round(m.observed_mz, 4),
                "Predicted m/z": round(m.predicted_mz, 4),
                "Error (Da)": round(m.signed_error, 4),
                "Peptide": m.peptide_record.peptide,
                "Start–End": f"{m.peptide_record.start + 1}–{m.peptide_record.end}",
                "Missed": m.peptide_record.missed_cleavages,
            } for m in s["matches"]]),
            width="stretch", hide_index=True,
        )
    else:
        st.info("No observed peak matched this candidate.")

    if s["unmatched_peaks"]:
        st.write("**Unmatched peaks:** " + ", ".join(f"{p:g}" for p in s["unmatched_peaks"]))

    st.write(f"**Sequence coverage map** — {s['covered_residues']} of {s['length']} residues covered")
    cells = []
    for pos, aa in enumerate(prot.sequence):
        style = "background:#66bb6a;color:#000;" if pos in s["covered_positions"] else ""
        cells.append(f"<span style='{style}'>{aa}</span>")
    st.markdown(
        "<div style='font-family:monospace;word-break:break-all;line-height:1.7'>" + "".join(cells) + "</div>",
        unsafe_allow_html=True,
    )


def coverage_header(summary):
    return summary["coverage_label"] + " (%)"


# ==========================================
# ADDED: page selection in the sidebar
# "Lab 1 & Lab 2" runs the original code below, unchanged.
# The other pages are shown, then st.stop() skips the lab code.
# ==========================================
with st.sidebar:
    st.title("SECB3103")
    page = st.radio("Page", [
        "Lab 1 & Lab 2",
        "PMF Protein Identification",
        "Assignment 1 · Conservation vs Connectivity",
        "Lab 3: Sequence Matching",          # <-- ADD THIS
    ])
    st.divider()

if page == "PMF Protein Identification":
    render_pmf_page()
    st.stop()
elif page.startswith("Assignment 1"):
    render_conservation_page()
    st.stop()
elif page == "Sequence Matching":     # <-- ADD
    render_matching_page()            # <-- ADD
    st.stop()                         # <-- ADD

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
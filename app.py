"""
app.py
SECB3103 Bioinformatics II — integrated Streamlit application.

  Page 1  Lab 1  Peptide Mass Fingerprinting (PMF) protein identification
  Page 2  Lab 2  Pairwise sequence alignment (global / local, from scratch)

Run with:  streamlit run app.py
"""

import html
from pathlib import Path

import pandas as pd
import streamlit as st

from alignment_engine import ARROWS, global_alignment, local_alignment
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

from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pmf_app.app import render_pmf_page

APP_DIR = Path(__file__).parent
DEFAULT_PEAKS = "748.31, 842.51, 910.51, 1179.60, 1350.68, 1515.62, 1632.77, 1913.02, 1931.92, 2211.10"
MAX_SEQ_LEN = 2000          # keeps the O(n*m) fill responsive
MAX_MATRIX_DISPLAY = 60     # largest sequence length drawn as the colour-coded HTML matrix

st.set_page_config(page_title="SECB3103 Bioinformatics II", layout="wide")

# Load monoisotopic residue masses (shared by both pages)
try:
    residue_masses = load_amino_acid_masses(APP_DIR / "amino_acid_masses.csv")
except FileNotFoundError:
    st.error("Missing 'amino_acid_masses.csv' in the application directory.")
    st.stop()


@st.cache_data
def load_bundled_candidates():
    text = (APP_DIR / "candidates.fasta").read_text(encoding="utf-8")
    return parse_fasta(text, residue_masses)


# ======================================================================================
# PAGE 1 — PMF (Lab 1)
# ======================================================================================
Entrez.email = "YOUR EMAIL HERE"   # <-- replace with your own email

def retrieve_data(id):
    handle = Entrez.efetch(db="protein", id=id, rettype="fasta", retmode="text")
    try:
        record = SeqIO.read(handle, "fasta")
    finally:
        handle.close()
    return record

def get_basic_analysis(sequence):
    seq_analysis = ProteinAnalysis(str(sequence))
    return {
        "length": len(sequence),
        "composition": seq_analysis.count_amino_acids(),
        "molecular_weight": seq_analysis.molecular_weight(),
        "isoelectric_point": seq_analysis.isoelectric_point(),
    }

def render_lab1_page():
    # text input (default P04637), Retrieve button, "Please enter Uniprot ID" warning,
    # then ID, description, sequence, 3 metrics (length / MW / pI),
    # and an amino acid composition bar chart with a count and percent table



  def render_pmf_page():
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


# ======================================================================================
# PAGE 2 — Pairwise alignment (Lab 2)
# ======================================================================================
def clean_sequence(raw):
    """Strip FASTA header lines, whitespace and digits; return upper-case letters only."""
    lines = [ln for ln in raw.splitlines() if not ln.strip().startswith(">")]
    return "".join(ch for ch in "".join(lines).upper() if not ch.isspace() and not ch.isdigit())


def validate_alignment_input(seq, label):
    if not seq:
        return f"{label} is empty."
    bad = sorted({ch for ch in seq if not ch.isalpha()})
    if bad:
        return f"{label} contains invalid characters: {' '.join(bad)} (letters only)."
    if len(seq) > MAX_SEQ_LEN:
        return f"{label} is {len(seq)} long; the limit is {MAX_SEQ_LEN}."
    return None


def matrix_html(res, seq1, seq2, show_arrows):
    """Colour-coded score matrix: path cells highlighted, optional traceback arrows."""
    matrix, tb = res["matrix"], res["traceback"]
    path = set(res["path"])
    start = res["path"][0] if res["path"] else None
    end = res["end_cell"]
    local = res["mode"] == "local"

    cell_css = "border:1px solid rgba(128,128,128,.45);padding:4px 8px;text-align:center;font-family:monospace;"
    head_css = cell_css + "background:rgba(128,128,128,.22);font-weight:700;"

    rows = ["<div style='overflow-x:auto'><table style='border-collapse:collapse;margin:auto'>"]
    rows.append("<tr><th style='%s'></th><th style='%s'>–</th>" % (head_css, head_css))
    rows.append("".join(f"<th style='{head_css}'>{html.escape(c)}</th>" for c in seq2))
    rows.append("</tr>")

    for i in range(len(seq1) + 1):
        label = "–" if i == 0 else html.escape(seq1[i - 1])
        rows.append(f"<tr><th style='{head_css}'>{label}</th>")
        for j in range(len(seq2) + 1):
            style = cell_css
            if (i, j) == end:
                style += "background:#ff9800;color:#000;font-weight:700;outline:2px solid #e65100;"
            elif (i, j) == start:
                style += "background:#4caf50;color:#000;font-weight:700;outline:2px solid #1b5e20;"
            elif (i, j) in path:
                style += "background:#a5d6a7;color:#000;font-weight:700;"
            elif local and matrix[i][j] == 0:
                style += "opacity:.55;"
            text = str(matrix[i][j])
            if show_arrows and tb[i][j]:
                text += "<br><span style='font-size:.8em'>" + "".join(ARROWS[m] for m in tb[i][j]) + "</span>"
            rows.append(f"<td style='{style}'>{text}</td>")
        rows.append("</tr>")
    rows.append("</table></div>")
    return "".join(rows)


def alignment_text(res):
    """Three-line alignment block with the match line in the middle, wrapped at 60 columns."""
    a1, ml, a2 = res["aligned_seq1"], res["match_line"], res["aligned_seq2"]
    width = 60
    p1, p2 = res["range1"][0], res["range2"][0]
    blocks = []
    for k in range(0, len(a1), width):
        c1, cm, c2 = a1[k:k + width], ml[k:k + width], a2[k:k + width]
        e1, e2 = p1 + len(c1.replace("-", "")), p2 + len(c2.replace("-", ""))
        blocks.append(
            f"Seq1 {p1 + 1:>5} {c1} {e1}\n"
            f"           {cm}\n"
            f"Seq2 {p2 + 1:>5} {c2} {e2}"
        )
        p1, p2 = e1, e2
    return "\n\n".join(blocks)


def render_alignment_page():
    st.title("Pairwise Sequence Alignment")
    st.caption(
        "Needleman-Wunsch (global) and Smith-Waterman (local), implemented from scratch "
        "in alignment_engine.py — no alignment library is used."
    )

    with st.expander("How the algorithms work (recurrences)"):
        st.markdown(
            "Let **s(a,b)** be *match* if the residues are equal, otherwise *mismatch*, and **g** the gap score.\n\n"
            "| | Global (Needleman-Wunsch) | Local (Smith-Waterman) |\n"
            "|---|---|---|\n"
            "| Border | `H[i][0] = i·g`, `H[0][j] = j·g` | `0` |\n"
            "| Cell | `H[i][j] = max(H[i-1][j-1]+s, H[i-1][j]+g, H[i][j-1]+g)` | same, but also `max(0, …)` |\n"
            "| Score | bottom-right cell `H[n][m]` | largest cell in the matrix |\n"
            "| Traceback | from `H[n][m]` back to `H[0][0]` | from the largest cell until a `0` is reached |\n"
        )

    # ---- Step 1: sequences ------------------------------------------------------------
    st.subheader("Step 1 — Enter two sequences")
    candidates = load_bundled_candidates()
    options = ["(type my own)"] + [f"{p.accession} — {p.name}" for p in candidates]

    def sequence_input(n, default):
        key = f"seq{n}"
        if key not in st.session_state:
            st.session_state[key] = default
        pick = st.selectbox(
            f"Sequence {n} source", options, key=f"pick{n}",
            help="Load a protein from the Lab 1 candidate list, or type/paste your own (FASTA headers are ignored).",
        )
        if st.session_state.get(f"last_pick{n}") != pick:
            st.session_state[f"last_pick{n}"] = pick
            if pick != options[0]:
                st.session_state[key] = candidates[options.index(pick) - 1].sequence
        return st.text_area(f"Sequence {n}", key=key, height=110)

    col_a, col_b = st.columns(2)
    with col_a:
        raw1 = sequence_input(1, "GATTACA")
    with col_b:
        raw2 = sequence_input(2, "GCATGCU")

    # ---- Step 2: options --------------------------------------------------------------
    st.subheader("Step 2 — Choose the method and scoring")
    mode = st.radio("Alignment type", ["Global (Needleman-Wunsch)", "Local (Smith-Waterman)"], horizontal=True)
    c1, c2, c3 = st.columns(3)
    match = c1.number_input("Match score", value=1, step=1)
    mismatch = c2.number_input("Mismatch score", value=-1, step=1)
    gap = c3.number_input("Gap score (penalty)", value=-1, step=1,
                          help="Added for every gap position, so use a negative number.")
    case_sensitive = st.checkbox("Case-sensitive comparison", value=False)
    if gap > 0:
        st.warning("A positive gap score rewards gaps; use a negative number for a penalty.")

    # ---- Step 3: run ------------------------------------------------------------------
    if st.button("Perform alignment", type="primary"):
        if case_sensitive:
            seq1, seq2 = clean_case(raw1), clean_case(raw2)
        else:
            seq1, seq2 = clean_sequence(raw1), clean_sequence(raw2)
        problems = [p for p in (validate_alignment_input(seq1, "Sequence 1"),
                                validate_alignment_input(seq2, "Sequence 2")) if p]
        if problems:
            for p in problems:
                st.error(p)
        else:
            run = global_alignment if mode.startswith("Global") else local_alignment
            st.session_state["aln"] = {
                "result": run(seq1, seq2, match, mismatch, gap),
                "seq1": seq1, "seq2": seq2,
                "settings": (mode, match, mismatch, gap),
            }

    data = st.session_state.get("aln")
    if not data:
        return
    res, seq1, seq2 = data["result"], data["seq1"], data["seq2"]
    mode_used, m_, mm_, g_ = data["settings"]

    st.divider()
    st.subheader("Step 3 — Results")
    st.caption(f"{mode_used} · match {m_} · mismatch {mm_} · gap {g_} · "
               f"lengths {len(seq1)} × {len(seq2)}")

    # Score + statistics
    k1, k2, k3, k4, k5 = st.columns(5)
    k1.metric("Alignment score", res["score"])
    k2.metric("Alignment length", res["length"])
    k3.metric("Identity", f"{res['identity_pct']:.1f}%")
    k4.metric("Mismatches", res["mismatches"])
    k5.metric("Gap positions", res["gaps"])

    # Aligned sequences
    st.markdown("#### Aligned sequences")
    if not res["path"]:
        st.info("No positive-scoring local alignment exists for these sequences and scores "
                "(every cell in the matrix is 0). Try a higher match score or a harsher mismatch/gap.")
    else:
        st.code(alignment_text(res), language=None)
        st.caption("`|` match   `.` mismatch   blank = gap   ·   numbers are 1-based residue positions")
        if res["mode"] == "local":
            r1, r2 = res["range1"], res["range2"]
            st.write(f"Local region: Sequence 1 residues **{r1[0] + 1}–{r1[1]}**, "
                     f"Sequence 2 residues **{r2[0] + 1}–{r2[1]}**.")

    # Matrix + traceback
    st.markdown("#### Scoring matrix with backtrace path")
    show_arrows = st.checkbox("Show traceback arrows in every cell (↖ diagonal, ↑ gap in Seq 2, ← gap in Seq 1)", value=False)
    if max(len(seq1), len(seq2)) <= MAX_MATRIX_DISPLAY:
        st.markdown(matrix_html(res, seq1, seq2, show_arrows), unsafe_allow_html=True)
        legend = ("<span style='background:#ff9800;color:#000;padding:2px 8px'>traceback begins here (score cell)</span> "
                  "<span style='background:#a5d6a7;color:#000;padding:2px 8px'>backtrace path</span> "
                  "<span style='background:#4caf50;color:#000;padding:2px 8px'>path start (where the alignment begins)</span>")
        if res["mode"] == "local":
            legend += " <span style='opacity:.55;padding:2px 8px'>faded = 0 (alignment may not pass)</span>"
        st.markdown(legend, unsafe_allow_html=True)
    else:
        st.info(f"The colour-coded matrix is drawn for sequences up to {MAX_MATRIX_DISPLAY} residues. "
                "Showing the plain table instead; the path is listed below.")
        st.dataframe(pd.DataFrame(res["matrix"]), width="stretch")

    st.download_button(
        "Download matrix (CSV)",
        pd.DataFrame(
            res["matrix"],
            index=["-"] + list(seq1), columns=["-"] + list(seq2),
        ).to_csv().encode("utf-8"),
        file_name="alignment_matrix.csv", mime="text/csv",
    )

    # Step-by-step traceback table
    if res["path"]:
        with st.expander("Step-by-step traceback (from the starting cell back)", expanded=False):
            names = {"diag": "↖ diagonal (match/mismatch)", "up": "↑ gap in Seq 2", "left": "← gap in Seq 1"}
            st.dataframe(
                pd.DataFrame([{
                    "Step": k,
                    "Cell (row, col)": str(step["from"]),
                    "Score": step["score"],
                    "Move": names[step["move"]],
                    "Seq 1": step["residue1"],
                    "Seq 2": step["residue2"],
                } for k, step in enumerate(res["steps"], start=1)]),
                width="stretch", hide_index=True,
            )
            st.write("**Path (start → end):** " + " → ".join(str(c) for c in res["path"]))
        ties = sum(1 for (i, j) in res["path"] if len(res["traceback"][i][j]) > 1)
        if ties:
            st.caption(f"{ties} cell(s) on the path had tied moves; the path shown prefers diagonal, then up, then left, "
                       "so other equally optimal alignments may exist.")


def clean_case(raw):
    """Like clean_sequence but keeps the original letter case."""
    lines = [ln for ln in raw.splitlines() if not ln.strip().startswith(">")]
    return "".join(ch for ch in "".join(lines) if not ch.isspace() and not ch.isdigit())


# ======================================================================================
# Navigation
# ======================================================================================
with st.sidebar:
    st.title("SECB3103")
    page = st.radio("Page", ["Lab 1 · PMF Protein Identification", "Lab 2 · Pairwise Alignment"])
    st.divider()


if page.startswith("Lab 1"):
    render_pmf_page()
else:
    render_alignment_page()

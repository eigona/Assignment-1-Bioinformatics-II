import time

import pandas as pd
import requests
import streamlit as st

from matching_engine import boyer_moore, match_reads, naive, parse_fastq, revcomp

EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SAMPLES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}
OTHER = "Other accession"
ALGORITHMS = {"Naive": naive, "Boyer–Moore": boyer_moore}
LINE_WIDTH = 60


@st.cache_data(show_spinner=False)
def fetch_genome(accession):
    """Return (description, sequence) for an NCBI nucleotide accession."""
    accession = accession.strip()
    if not accession:
        raise ValueError("Please enter an accession.")
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    try:
        response = requests.get(EFETCH_URL, params=params, timeout=60)
    except requests.RequestException as exc:
        raise ValueError(f"Could not reach NCBI. Check your internet connection. ({type(exc).__name__})")
    if response.status_code == 429:
        raise ValueError("NCBI is receiving too many requests. Wait a few seconds and try again.")
    if response.status_code >= 500:
        raise ValueError(f"NCBI is unavailable right now (HTTP {response.status_code}). Try again later.")
    lines = response.text.strip().splitlines()
    if response.status_code != 200 or not lines or not lines[0].startswith(">"):
        raise ValueError(f"No nucleotide record found for accession '{accession}'.")

    description, parts = lines[0][1:], []
    for line in lines[1:]:
        if line.startswith(">"):        # only the first record is used
            break
        parts.append(line.strip())
    sequence = "".join(parts).upper()
    if not sequence:
        raise ValueError(f"Accession '{accession}' has no sequence.")
    return description, sequence


def gc_content(sequence):
    return 100 * (sequence.count("G") + sequence.count("C")) / len(sequence)


def format_offsets(result):
    parts = []
    if result["forward"]:
        parts.append(", ".join(map(str, result["forward"])))
    if result["reverse"]:
        label = "reverse: " if result["forward"] else ""
        parts.append(label + ", ".join(map(str, result["reverse"])))
    return "; ".join(parts)


def results_table(results):
    return pd.DataFrame([{
        "Read": r["name"],
        "Matches": "Yes" if r["strand"] != "no match" else "No",
        "Times": len(r["forward"]) + len(r["reverse"]),
        "Strand": r["strand"],
        "Offsets (0-based)": format_offsets(r),
    } for r in results])


def draw_match(genome, pattern, offset, flank=10):
    """Text drawing of the pattern under the part of the genome it matches."""
    start = max(0, offset - flank)
    end = min(len(genome), offset + len(pattern) + flank)
    segment = genome[start:end]
    pad = " " * (offset - start)
    bars = pad + "".join("|" if a == b else " " for a, b in zip(genome[offset:], pattern))
    read_line = pad + pattern

    blocks = []
    for k in range(0, len(segment), LINE_WIDTH):
        blocks.append(
            f"Genome {start + k:>7}  {segment[k:k + LINE_WIDTH]}\n"
            f"{'':16}{bars[k:k + LINE_WIDTH]}\n"
            f"Read {'':>9}  {read_line[k:k + LINE_WIDTH]}"
        )
    return "\n\n".join(blocks)


# --------------------------------------------------------------------------------------
# Tab 1
# --------------------------------------------------------------------------------------
def genome_tab():
    choice = st.selectbox("Genome", list(SAMPLES) + [OTHER], key="sm_choice")
    if choice == OTHER:
        accession = st.text_input("NCBI accession", key="sm_accession", placeholder="e.g. NC_045512.2")
    else:
        accession = SAMPLES[choice]

    if st.button("Fetch genome", type="primary"):
        try:
            with st.spinner("Downloading from NCBI…"):
                description, sequence = fetch_genome(accession)
        except ValueError as exc:
            st.error(str(exc))
        else:
            st.session_state["sm_genome"] = {
                "accession": accession.strip(), "description": description, "sequence": sequence,
            }
            st.session_state.pop("sm_run", None)    # old results belong to the old genome

    genome = st.session_state.get("sm_genome")
    if not genome:
        st.info("Choose a genome and press **Fetch genome**.")
        return
    st.write(f"**Description:** {genome['description']}")
    c1, c2 = st.columns(2)
    c1.metric("Length (bases)", f"{len(genome['sequence']):,}")
    c2.metric("GC content", f"{gc_content(genome['sequence']):.2f}%")


# --------------------------------------------------------------------------------------
# Tab 2
# --------------------------------------------------------------------------------------
def run_matching(reads, genome, names):
    runs = {}
    for name in names:
        bar = st.progress(0.0, text=f"Running {name}…")
        step = max(1, len(reads) // 100)

        def progress(done, total, bar=bar, name=name, step=step):
            if done % step == 0 or done == total:
                bar.progress(done / total, text=f"Running {name}… {done}/{total} reads")

        start = time.perf_counter()
        results = match_reads(reads, genome["sequence"], ALGORITHMS[name], progress)
        runs[name] = {"seconds": time.perf_counter() - start, "results": results}
        bar.empty()
    return runs


def matching_tab():
    genome = st.session_state.get("sm_genome")
    if not genome:
        st.info("Fetch a genome in the **Genome** tab first.")
        return
    st.caption(f"Genome: {genome['description']}")

    uploaded = st.file_uploader("Reads file (FASTQ)", type=["fastq", "fq"], key="sm_file")
    reads = []
    if uploaded:
        try:
            reads = parse_fastq(uploaded.getvalue().decode("utf-8", errors="replace"))
        except ValueError as exc:
            st.error(str(exc))

    if reads:
        count = st.number_input(f"Number of reads to match (file has {len(reads):,})",
                                min_value=1, max_value=len(reads),
                                value=min(100, len(reads)), step=100)
        choice = st.radio("Algorithm", ["Naive", "Boyer–Moore", "Both"], index=2,
                          horizontal=True, key="sm_algorithm")
        if count > 500:
            st.warning("Pure Python matching is slow for large numbers of reads. This may take minutes.")
        if st.button("Match reads", type="primary"):
            names = list(ALGORITHMS) if choice == "Both" else [choice]
            st.session_state["sm_run"] = {
                "genome": genome["description"], "count": int(count), "choice": choice,
                "runs": run_matching(reads[:int(count)], genome, names),
            }

    run = st.session_state.get("sm_run")
    if not run:
        if not uploaded:
            st.info("Upload the reads file to start.")
        return

    runs = run["runs"]
    columns = st.columns(len(runs))
    for column, (name, data) in zip(columns, runs.items()):
        with column:
            st.subheader(name)
            st.metric("Execution time", f"{data['seconds']:.3f} s")
            st.dataframe(results_table(data["results"]), hide_index=True, width="stretch")

    if len(runs) == 2:
        a, b = (data["results"] for data in runs.values())
        same = all(x["forward"] == y["forward"] and x["reverse"] == y["reverse"] for x, y in zip(a, b))
        if same:
            st.success("Both algorithms returned the same offsets.")
        else:
            st.error("The two algorithms returned different offsets.")

    st.divider()
    st.subheader("View one read on the genome")
    results = next(iter(runs.values()))["results"]
    index = st.selectbox("Read", range(len(results)),
                         format_func=lambda i: f"{results[i]['name']} ({results[i]['strand']})")
    result = results[index]
    hits = [("forward", o) for o in result["forward"]] + [("reverse", o) for o in result["reverse"]]
    if not hits:
        st.warning("This read does not match the genome on either strand.")
        st.code(result["read"], language=None)
        return
    strand, offset = st.selectbox("Match", hits, format_func=lambda h: f"{h[0]} strand, offset {h[1]}")
    pattern = result["read"]
    if strand == "reverse":
        pattern = revcomp(pattern)
        st.caption("Reverse strand: the line labelled Read is the reverse complement of the read.")
        st.text("Original read:")
        st.code(result["read"], language=None)
    st.code(draw_match(genome["sequence"], pattern, offset), language=None)


# --------------------------------------------------------------------------------------
# Tab 3
# --------------------------------------------------------------------------------------
def report_tab():
    run = st.session_state.get("sm_run")
    if not run:
        st.info("Run the matching in the **Matching** tab first.")
        return
    results = next(iter(run["runs"].values()))["results"]
    total = len(results)
    unmatched = sum(r["strand"] == "no match" for r in results)
    matched = total - unmatched
    forward = sum(bool(r["forward"]) for r in results)
    reverse_only = sum(r["strand"] == "reverse" for r in results)

    def share(n):
        return f"{n} ({100 * n / total:.1f}%)"

    st.write(f"**Genome:** {run['genome']}")
    st.write(f"**Number of reads:** {total:,}")
    st.write(f"**Algorithm:** {' and '.join(run['runs'])}")

    c1, c2 = st.columns(2)
    c1.metric("Reads that match", share(matched))
    c2.metric("Reads that do not match", share(unmatched))
    c3, c4 = st.columns(2)
    c3.metric("Match on the forward strand", share(forward))
    c4.metric("Only as reverse complement", share(reverse_only))

    st.subheader("Execution time")
    for column, (name, data) in zip(st.columns(len(run["runs"])), run["runs"].items()):
        column.metric(name, f"{data['seconds']:.3f} s")
    if len(run["runs"]) == 1:
        st.caption("Choose **Both** in the Matching tab to compare the two algorithms.")

    st.subheader("Reads")
    table = results_table(results)[["Read", "Strand", "Offsets (0-based)"]]
    st.dataframe(table, hide_index=True, width="stretch")
    st.download_button("Download CSV", table.to_csv(index=False), file_name="matching_report.csv",
                       mime="text/csv")


def render_matching_page():
    st.title("Sequence Matching")
    st.caption("SECB3103 Bioinformatics II — exact matching of reads to a genome")
    tab1, tab2, tab3 = st.tabs(["① Genome", "② Matching", "③ Report"])
    with tab1:
        genome_tab()
    with tab2:
        matching_tab()
    with tab3:
        report_tab()
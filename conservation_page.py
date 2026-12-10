"""
conservation_page.py
Assignment 1, Task 5: "Are well-connected proteins well conserved?" page.

The page only reads what pipeline.py saved in data/<SEED>/, so after the first
retrieval it works without network access.
"""

import html
import json
from pathlib import Path

import altair as alt
import networkx as nx
import pandas as pd
import streamlit as st
from scipy.stats import spearmanr

from msa_engine import LOG2_20, column_profile
from network_engine import CENTRALITY_MEASURES
from pipeline import run_pipeline
from ppi_data import DATA_DIR, N_PARTNERS, SCORE_CUTOFF, SPECIES

DEFAULT_SEED = "CASP3"
INTERPRETATION_FILE = Path(__file__).resolve().parent / "interpretation.md"
MSA_LINE_WIDTH = 60

MEANING = {
    "Degree": "has the most interaction partners (a hub)",
    "Betweenness": "lies on the most shortest paths (a connector between parts of the network)",
    "Closeness": "is the fewest steps from every other protein",
    "Eigenvector": "is connected to proteins that are themselves well connected",
    "PageRank": "is important through its own links and those of its neighbours",
}


@st.cache_resource(show_spinner=False)
def load_results(seed):
    """Everything is read from disk (fast); the first call per seed is cached in memory."""
    return run_pipeline(seed)


def has_saved_data(seed):
    return (DATA_DIR / seed.upper() / "dataset.json").exists()


# --------------------------------------------------------------------------------------
# Drawing helpers
# --------------------------------------------------------------------------------------
def network_chart(graph, results, seed):
    pos = nx.spring_layout(graph, seed=7, k=1.2 / max(len(graph) ** 0.5, 1))
    edges = pd.DataFrame([
        {"x": pos[a][0], "y": pos[a][1], "x2": pos[b][0], "y2": pos[b][1],
         "A": a, "B": b, "score": d["score"]}
        for a, b, d in graph.edges(data=True)
    ])
    nodes = pd.DataFrame([
        {"x": pos[n][0], "y": pos[n][1], "Protein": n,
         "Partners": int(results.loc[n, "Partners"]),
         "Conservation": round(float(results.loc[n, "Conservation"]), 3),
         "Seed": "Seed" if n == seed else "Partner"}
        for n in graph.nodes
    ])
    axis = alt.Axis(title=None, labels=False, ticks=False, domain=False, grid=False)
    base_x = alt.X("x:Q", axis=axis)
    base_y = alt.Y("y:Q", axis=axis)

    edge_layer = alt.Chart(edges).mark_rule(color="#9aa5b1").encode(
        x=base_x, y=base_y, x2="x2:Q", y2="y2:Q",
        strokeWidth=alt.StrokeWidth("score:Q", scale=alt.Scale(domain=[SCORE_CUTOFF, 1], range=[0.5, 3]),
                                    legend=None),
        opacity=alt.value(0.6),
        tooltip=["A", "B", alt.Tooltip("score:Q", format=".3f")],
    )
    node_layer = alt.Chart(nodes).mark_circle(stroke="#1f2933", strokeWidth=1, opacity=1).encode(
        x=base_x, y=base_y,
        size=alt.Size("Partners:Q", scale=alt.Scale(range=[150, 1400]), title="Partners"),
        color=alt.Color("Conservation:Q", scale=alt.Scale(scheme="viridis"), title="Conservation"),
        tooltip=["Protein", "Partners", "Conservation", "Seed"],
    )
    label_layer = alt.Chart(nodes).mark_text(dy=-16, fontSize=12, fontWeight="bold").encode(
        x=base_x, y=base_y, text="Protein",
        color=alt.condition(alt.datum.Seed == "Seed", alt.value("#d1495b"), alt.value("#52606d")),
    )
    return (edge_layer + node_layer + label_layer).properties(height=520).configure_view(stroke=None)


def _cell_colour(value, included):
    """White -> dark blue by conservation; grey for columns left out (> 50% gaps)."""
    if not included:
        return "#e4e7eb", "#7b8794"
    t = max(0.0, min(1.0, value / LOG2_20))
    low, high = (247, 251, 255), (8, 69, 148)
    rgb = tuple(round(lo + (hi - lo) * t) for lo, hi in zip(low, high))
    return "#%02x%02x%02x" % rgb, ("#ffffff" if t > 0.55 else "#102a43")


def msa_html(labels, aligned, profile):
    colours = [_cell_colour(c["conservation"], c["included"]) for c in profile]
    label_width = max(len(l) for l in labels) + 1
    blocks = []
    length = len(aligned[0])
    for start in range(0, length, MSA_LINE_WIDTH):
        end = min(start + MSA_LINE_WIDTH, length)
        lines = [" " * label_width + f"<span style='color:#7b8794'>{start + 1}</span>"]
        for label, row in zip(labels, aligned):
            cells = []
            for pos in range(start, end):
                bg, fg = colours[pos]
                cells.append(f"<span style='background:{bg};color:{fg}'>{html.escape(row[pos])}</span>")
            lines.append(html.escape(label.ljust(label_width)) + "".join(cells))
        blocks.append("<br>".join(lines))
    # <br> instead of newlines, so Streamlit's markdown does not reflow the alignment
    return ("<div style='overflow-x:auto;padding-bottom:6px'><div style='white-space:pre;font-family:monospace;"
            "font-size:13px;line-height:1.35'>" + "<br><br>".join(blocks) + "</div></div>")


def spearman_table(results):
    rows = []
    for measure in CENTRALITY_MEASURES:
        data = results[[measure, "Conservation"]].dropna()
        rho, p = spearmanr(data[measure], data["Conservation"])
        rows.append({"Centrality": measure, "Spearman ρ": rho, "p-value": p, "n": len(data)})
    return pd.DataFrame(rows)


def strength(rho):
    a = abs(rho)
    word = "very weak" if a < 0.2 else "weak" if a < 0.4 else "moderate" if a < 0.6 else "strong"
    return f"{word} {'positive' if rho > 0 else 'negative'}"


# --------------------------------------------------------------------------------------
# Page
# --------------------------------------------------------------------------------------
def render_conservation_page():
    st.title("Are well-connected proteins well conserved?")
    st.caption("SECB3103 Assignment 1 · STRING interaction network + own multiple sequence "
               "alignment (centre-star, BLOSUM62) + Shannon-entropy conservation")

    # ---- Seed and data ----------------------------------------------------------------
    st.subheader("Seed protein")
    c1, c2 = st.columns([3, 2])
    seed = c1.text_input("Gene name of the seed protein", value=st.session_state.get("a1_seed", DEFAULT_SEED),
                         help="Matric number ending in 4 → CASP3").strip().upper()
    c2.write("")
    c2.write("")
    clicked = c2.button("Retrieve and analyse", type="primary", disabled=not seed)

    if clicked:
        with st.status(f"Running the pipeline for {seed}…", expanded=True) as status:
            try:
                load_results.clear()
                run_pipeline(seed, progress=status.write)
                st.session_state["a1_seed"] = seed
                status.update(label=f"Pipeline finished for {seed}", state="complete", expanded=False)
            except Exception as exc:          # network down, unknown gene, ...
                status.update(label="Pipeline failed", state="error")
                st.error(f"{type(exc).__name__}: {exc}")
                return

    active = st.session_state.get("a1_seed") or (seed if has_saved_data(seed) else None)
    if not active or not has_saved_data(active):
        st.info("No saved data for this seed yet. Press **Retrieve and analyse** (needs internet the first "
                "time), or run `python pipeline.py " + (seed or "CASP3") + "` in a terminal.")
        return

    out = load_results(active)
    dataset, alignments, graph, results = out["dataset"], out["alignments"], out["graph"], out["results"]
    seed_name = dataset["seed"]
    st.success(f"Showing **{seed_name}** and {len(dataset['proteins']) - 1} partners · data retrieved "
               f"{dataset['retrieved']} · loaded from `data/{active}/` (works offline)")

    tab1, tab2, tab3, tab4 = st.tabs(["① PPI data", "② Centrality", "③ Conservation", "④ Analysis"])

    # ---- 1. PPI data ------------------------------------------------------------------
    with tab1:
        k1, k2, k3, k4 = st.columns(4)
        k1.metric("Nodes (proteins)", graph.number_of_nodes())
        k2.metric("Edges (interactions)", graph.number_of_edges())
        k3.metric("STRING cut-off", f"≥ {SCORE_CUTOFF}")
        k4.metric("Retrieved", dataset["retrieved"])

        st.markdown("#### Network drawing")
        st.caption("Node size = number of partners · colour = conservation score · "
                   "line width = STRING combined score · seed label in red")
        st.altair_chart(network_chart(graph, results, seed_name), use_container_width=True)

        st.markdown("#### Interaction table (among the 21 proteins)")
        cols = [c for c in ["preferredName_A", "preferredName_B", "score", "escore", "dscore",
                            "tscore", "ascore", "pscore", "nscore", "fscore"] if c in out["network_df"]]
        st.dataframe(out["network_df"][cols], hide_index=True, use_container_width=True)
        st.caption("score = combined confidence · escore experiments · dscore databases · "
                   "tscore text mining · ascore co-expression · pscore/nscore/fscore genomic context")

        with st.expander(f"How the {N_PARTNERS} partners were chosen"):
            st.write(f"Going down the STRING list of {seed_name}'s partners (score ≥ {SCORE_CUTOFF}), a partner is "
                     f"kept if it has a reviewed UniProt entry with the same gene name in at least 3 of the "
                     f"{len(SPECIES)} species and a human sequence of at most 1,000 residues.")
            st.dataframe(pd.DataFrame(dataset["selection_log"]), hide_index=True, use_container_width=True)

        with st.expander("Families retrieved from UniProt"):
            fam_rows = []
            for gene in dataset["proteins"]:
                fam = dataset["families"][gene]
                human = next((r for r in fam if r["taxon"] == 9606), None)
                fam_rows.append({"Protein": gene, "Sequences": len(fam),
                                 "Human length": human["length"] if human else None,
                                 "Species": ", ".join(r["species"] for r in fam)})
            st.dataframe(pd.DataFrame(fam_rows), hide_index=True, use_container_width=True)

    # ---- 2. Centrality ----------------------------------------------------------------
    with tab2:
        st.markdown("#### Five centrality measures for every protein")
        table = results[["Partners"] + CENTRALITY_MEASURES].reset_index()
        st.dataframe(
            table, hide_index=True, use_container_width=True,
            column_config={m: st.column_config.ProgressColumn(m, format="%.3f", min_value=0,
                                                              max_value=float(table[m].max()) or 1.0)
                           for m in CENTRALITY_MEASURES},
        )
        st.caption("All measures are normalised by NetworkX and computed on the unweighted network: "
                   "a STRING score is a confidence, not a distance.")

        measure = st.selectbox("Rank proteins by", CENTRALITY_MEASURES, key="a1_rank_measure")
        ranked = results[[measure]].reset_index().sort_values(measure, ascending=False)
        bar = alt.Chart(ranked).mark_bar().encode(
            x=alt.X(f"{measure}:Q"),
            y=alt.Y("Protein:N", sort="-x", title=None),
            color=alt.condition(alt.datum.Protein == seed_name, alt.value("#d1495b"), alt.value("#3e7cb1")),
            tooltip=["Protein", alt.Tooltip(f"{measure}:Q", format=".3f")],
        ).properties(height=22 * len(ranked))
        st.altair_chart(bar, use_container_width=True)

        st.markdown("#### What the measures say")
        lines = []
        for m in CENTRALITY_MEASURES:
            top = results[m].idxmax()
            lines.append(f"- **{m}:** {top} ({results.loc[top, m]:.3f}) {MEANING[m]}.")
        st.markdown("\n".join(lines))
        st.caption(f"The seed is linked to every partner by construction, so {seed_name} is expected to top "
                   "most measures; the ranking among the partners is the informative part.")

    # ---- 3. Conservation ---------------------------------------------------------------
    with tab3:
        proteins = dataset["proteins"]
        gene = st.selectbox("Protein", proteins, index=0, key="a1_protein")
        aln = alignments[gene]
        profile = column_profile(aln["aligned"])
        kept = sum(c["included"] for c in profile)

        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("Sequences", aln["n_sequences"])
        m2.metric("Alignment length", aln["length"])
        m3.metric("Columns scored (≤50% gaps)", kept)
        m4.metric("SP score (BLOSUM62)", f"{aln['sp_score']:,}")
        m5.metric("Conservation", f"{aln['conservation']:.3f}", help=f"Maximum is log₂20 = {LOG2_20:.2f}")
        st.caption(f"Centre sequence of the centre-star alignment: **{aln['centre']}**")

        st.markdown("#### Multiple sequence alignment")
        st.caption("Column colour = conservation (white = variable, dark blue = identical) · "
                   "grey = more than 50% gaps, left out of the score")
        st.html(msa_html(aln["labels"], aln["aligned"], profile))
        fasta = "".join(f">{l}\n{s}\n" for l, s in zip(aln["labels"], aln["aligned"]))
        st.download_button("Download alignment (FASTA)", fasta, file_name=f"{gene}_msa.fasta")

        st.markdown("#### Per-column conservation")
        prof_df = pd.DataFrame(profile)
        prof_df["Column"] = prof_df["included"].map({True: "scored", False: "> 50% gaps"})
        col_chart = alt.Chart(prof_df).mark_bar().encode(
            x=alt.X("position:Q", title="Alignment column", scale=alt.Scale(domain=[1, len(profile)], nice=False)),
            y=alt.Y("conservation:Q", title="log₂20 − entropy (bits)", scale=alt.Scale(domain=[0, LOG2_20])),
            color=alt.Color("Column:N", scale=alt.Scale(domain=["scored", "> 50% gaps"],
                                                        range=["#3e7cb1", "#cbd2d9"])),
            tooltip=["position", alt.Tooltip("entropy:Q", format=".2f"),
                     alt.Tooltip("conservation:Q", format=".2f"), alt.Tooltip("gap_fraction:Q", format=".0%")],
        ).properties(height=220)
        st.altair_chart(col_chart, use_container_width=True)

        with st.expander("Conservation of all 21 families"):
            cons = results[["Conservation", "Sequences"]].reset_index().sort_values("Conservation", ascending=False)
            st.altair_chart(alt.Chart(cons).mark_bar().encode(
                x=alt.X("Conservation:Q", scale=alt.Scale(domain=[0, LOG2_20])),
                y=alt.Y("Protein:N", sort="-x", title=None),
                color=alt.condition(alt.datum.Protein == seed_name, alt.value("#d1495b"), alt.value("#3e7cb1")),
                tooltip=["Protein", alt.Tooltip("Conservation:Q", format=".3f"), "Sequences"],
            ).properties(height=22 * len(cons)), use_container_width=True)

    # ---- 4. Analysis -------------------------------------------------------------------
    with tab4:
        measure = st.selectbox("Centrality measure for the scatter plot", CENTRALITY_MEASURES, key="a1_scatter")
        sp = results[[measure, "Conservation", "Partners"]].reset_index()
        sp["Role"] = sp["Protein"].map(lambda p: "Seed" if p == seed_name else "Partner")
        points = alt.Chart(sp).mark_circle(size=110, opacity=0.85).encode(
            x=alt.X(f"{measure}:Q"),
            y=alt.Y("Conservation:Q", scale=alt.Scale(zero=False)),
            color=alt.Color("Role:N", scale=alt.Scale(domain=["Seed", "Partner"], range=["#d1495b", "#3e7cb1"])),
            tooltip=["Protein", alt.Tooltip(f"{measure}:Q", format=".3f"),
                     alt.Tooltip("Conservation:Q", format=".3f"), "Partners"],
        )
        labels = alt.Chart(sp).mark_text(dx=8, align="left", fontSize=11, color="#52606d").encode(
            x=f"{measure}:Q", y="Conservation:Q", text="Protein")
        st.altair_chart((points + labels).properties(height=440), use_container_width=True)

        st.markdown("#### Spearman correlation with conservation (all five measures)")
        corr = spearman_table(results)
        st.dataframe(corr, hide_index=True, use_container_width=True,
                     column_config={"Spearman ρ": st.column_config.NumberColumn(format="%.3f"),
                                    "p-value": st.column_config.NumberColumn(format="%.4f")})
        best = corr.loc[corr["Spearman ρ"].abs().idxmax()]
        n_sig = int((corr["p-value"] < 0.05).sum())
        st.caption(f"Strongest: {best['Centrality']} (ρ = {best['Spearman ρ']:.3f}, {strength(best['Spearman ρ'])}, "
                   f"p = {best['p-value']:.3f}) · {n_sig} of 5 measures significant at p < 0.05 · n = {int(best['n'])}")

        st.markdown("#### Answer to the biologist")
        text = INTERPRETATION_FILE.read_text(encoding="utf-8").strip() if INTERPRETATION_FILE.exists() else ""
        if not text or text.startswith("TODO"):
            st.warning("Write your interpretation (at most 200 words) in `interpretation.md`, "
                       "after looking at the numbers above.")
        else:
            st.markdown(text)
            words = len(text.split())
            st.caption(f"{words} words" + (" — over the 200-word limit!" if words > 200 else ""))


import streamlit as st
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from pathlib import Path
import sys


# PATHS AND IMPORTS
ROOT = Path(__file__).resolve().parents[2]

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from Assignment1.functions.alignment import build_msa, column_entropy
from Assignment1.functions.network_analysis import generate_network

DATA_DIR = ROOT / "Assignment1" / "data"
OUTPUT_DIR = ROOT / "Assignment1" / "outputs"


# HELPER FUNCTIONS
def latest_file(folder, pattern):
    files = sorted(folder.glob(pattern))
    return files[-1] if files else None


def find_column(dataframe, candidates):
    """Find a column using possible column names."""

    for candidate in candidates:
        for column in dataframe.columns:
            if column.lower().replace(" ", "_") == candidate.lower():
                return column

    return None


def load_data():

    files = {
        "network": latest_file(
            DATA_DIR, "RAD51_family_network_*.csv"
        ),
        "sequences": latest_file(
            DATA_DIR, "RAD51_all_family_sequences_*.csv"
        ),
        "centralities": latest_file(
            OUTPUT_DIR, "RAD51_centralities_*.csv"
        ),
        "metrics": latest_file(
            OUTPUT_DIR, "RAD51_alignment_metrics_*.csv"
        )
    }

    missing = [
        name for name, file in files.items()
        if file is None
    ]

    if missing:
        st.error(
            "Missing required files: " + ", ".join(missing)
        )
        st.info(
            "Please run the Assignment 1 retrieval and analysis "
            "scripts before opening this application."
        )
        return None

    return {
        name: pd.read_csv(file)
        for name, file in files.items()
    }


# APPLICATION HEADER

st.title("🧬 RAD51 Protein Interaction Analysis")

st.write(
    "An interactive bioinformatics application for exploring "
    "protein interactions, sequence conservation, network "
    "centrality and their biological relationships."
)

st.caption(
    "Bioinformatics II | Assignment 1 | Seed Protein: RAD51"
)

st.divider()


# LOAD DATA
data = load_data()

if data is not None:

    network_df = data["network"]
    family_df = data["sequences"]
    centrality_df = data["centralities"]
    metrics_df = data["metrics"]

    # Identify important columns
    gene_col = find_column(
        family_df,
        ["gene_name", "gene", "protein"]
    )

    sequence_col = find_column(
        family_df,
        ["sequence", "protein_sequence", "amino_acid_sequence"]
    )

    protein_col = find_column(
        centrality_df,
        ["protein", "gene_name", "name"]
    )

    conservation_col = find_column(
        metrics_df,
        ["conservation_score"]
    )

    if not all([
        gene_col,
        sequence_col,
        protein_col,
        conservation_col
    ]):

        st.error(
            "A required column could not be identified. "
            "Please check the CSV column names."
        )

        st.write("Family sequence columns:", list(family_df.columns))
        st.write("Centrality columns:", list(centrality_df.columns))
        st.write("Metrics columns:", list(metrics_df.columns))

    else:

        # 1. PROTEIN INTERACTION NETWORK
        st.header("1. Protein-Protein Interaction Network")

        graph = generate_network(network_df)

        col1, col2, col3 = st.columns(3)

        with col1:
            st.metric("Number of Proteins", graph.number_of_nodes())

        with col2:
            st.metric("Number of Interactions", graph.number_of_edges())

        with col3:
            st.metric("Selected Protein", "RAD51")

        st.subheader("STRING Interaction Data")

        st.dataframe(
            network_df,
            width="stretch"
        )

        st.subheader("RAD51 Protein Interaction Network")

        fig, ax = plt.subplots(figsize=(12, 8))

        positions = nx.spring_layout(
            graph,
            seed=42
        )

        nx.draw_networkx(
            graph,
            positions,
            ax=ax,
            with_labels=True,
            node_size=1100,
            font_size=8,
            edge_color="gray"
        )

        ax.set_title("RAD51 Protein Interaction Network")
        ax.axis("off")

        st.pyplot(fig)
        plt.close(fig)

        # 2. CENTRALITY ANALYSIS
        st.divider()

        st.header("2. Network Centrality Analysis")

        st.write(
            "Centrality measures identify the importance "
            "of proteins within the interaction network."
        )

        st.dataframe(
            centrality_df,
            width="stretch"
        )

        centrality_options = [
            "degree_centrality",
            "betweenness_centrality",
            "closeness_centrality",
            "eigenvector_centrality",
            "pagerank"
        ]

        available_centralities = [
            column for column in centrality_options
            if column in centrality_df.columns
        ]

        if available_centralities:

            selected_centrality = st.selectbox(
                "Choose a centrality measure:",
                available_centralities
            )

            chart_data = centrality_df.set_index(protein_col)

            st.bar_chart(
                chart_data[selected_centrality]
            )

        else:
            st.warning("Centrality columns are unavailable.")


        # 3. MULTIPLE SEQUENCE ALIGNMENT
        st.divider()

        st.header("3. Multiple Sequence Alignment")

        gene_list = sorted(
            family_df[gene_col].dropna().unique().tolist()
        )

        selected_gene = st.selectbox(
            "Select a protein family:",
            gene_list
        )

        selected_family = family_df[
            family_df[gene_col] == selected_gene
        ].copy()

        sequences = (
            selected_family[sequence_col]
            .dropna()
            .astype(str)
            .tolist()
        )

        if len(sequences) >= 2:

            alignment = build_msa(sequences)

            alignment_length = len(alignment[0])

            col1, col2 = st.columns(2)

            with col1:
                st.metric(
                    "Number of Sequences",
                    len(alignment)
                )

            with col2:
                st.metric(
                    "Alignment Length",
                    alignment_length
                )

            with st.expander("View Aligned Sequences"):

                for index, sequence in enumerate(alignment):
                    st.text(
                        f"Sequence {index + 1}: {sequence}"
                    )

            # 4. CONSERVATION ANALYSIS

            st.divider()

            st.header("4. Sequence Conservation Analysis")

            entropy_values = []
            conservation_values = []

            total_sequences = len(alignment)

            max_entropy = 4.321928094887363  # log2(20)

            for position in range(alignment_length):

                column = [
                    sequence[position]
                    for sequence in alignment
                ]

                entropy = column_entropy(column)

                gap_fraction = column.count("-") / total_sequences

                entropy_values.append(entropy)

                if gap_fraction <= 0.5:
                    conservation = max_entropy - entropy
                else:
                    conservation = None

                conservation_values.append(conservation)

            conservation_df = pd.DataFrame({
                "Position": range(1, alignment_length + 1),
                "Entropy": entropy_values,
                "Conservation Score": conservation_values
            })

            st.write(
                "Per-column entropy and conservation scores "
                "are calculated from the selected alignment."
            )

            st.dataframe(
                conservation_df,
                width="stretch"
            )

            st.subheader("Conservation Across Alignment Positions")

            chart_df = conservation_df.set_index("Position")

            st.line_chart(
                chart_df["Conservation Score"]
            )

            selected_metric = metrics_df[
                metrics_df["gene_name"] == selected_gene
            ]

            if not selected_metric.empty:

                st.write("**Family Conservation Summary**")

                st.dataframe(
                    selected_metric,
                    width="stretch"
                )

        else:

            st.warning(
                "This protein family does not contain "
                "enough sequences for multiple sequence alignment."
            )

        # 5. CONSERVATION VS CENTRALITY
        st.divider()

        st.header("5. Conservation vs Network Centrality")

        comparison_df = metrics_df.merge(
            centrality_df,
            left_on="gene_name",
            right_on=protein_col,
            how="inner"
        )

        if not comparison_df.empty and available_centralities:

            selected_measure = st.selectbox(
                "Select centrality measure for scatter plot:",
                available_centralities,
                key="scatter_centrality"
            )

            fig, ax = plt.subplots(figsize=(9, 6))

            ax.scatter(
                comparison_df[selected_measure],
                comparison_df[conservation_col]
            )

            ax.set_xlabel(selected_measure)
            ax.set_ylabel("Conservation Score")
            ax.set_title(
                "Protein Conservation vs " + selected_measure
            )

            ax.grid(True)

            st.pyplot(fig)
            plt.close(fig)

        else:

            st.warning(
                "Unable to compare conservation and centrality data."
            )

        # 6. SPEARMAN CORRELATION
        st.divider()

        st.header("6. Spearman Correlation Analysis")

        correlation_results = []

        for measure in available_centralities:

            valid_data = comparison_df[
                [conservation_col, measure]
            ].dropna()

            if len(valid_data) >= 2:

                rho, p_value = spearmanr(
                    valid_data[conservation_col],
                    valid_data[measure]
                )

                correlation_results.append({
                    "Centrality Measure": measure,
                    "Spearman Correlation": rho,
                    "P-value": p_value
                })

        correlation_df = pd.DataFrame(correlation_results)

        if not correlation_df.empty:

            st.write(
                "Spearman correlation evaluates the relationship "
                "between protein conservation and each network "
                "centrality measure."
            )

            st.dataframe(
                correlation_df,
                width="stretch"
            )

            strongest = correlation_df.loc[
                correlation_df["Spearman Correlation"].abs().idxmax()
            ]

            rho = strongest["Spearman Correlation"]
            measure = strongest["Centrality Measure"]

            if rho > 0:
                relationship = "positive"
            elif rho < 0:
                relationship = "negative"
            else:
                relationship = "no monotonic"

            st.subheader("Biological Interpretation")

            st.write(
                f"The strongest observed association is between "
                f"sequence conservation and {measure}, with a "
                f"Spearman correlation coefficient of {rho:.3f}. "
                f"This indicates a {relationship} relationship "
                f"within the selected protein network."
            )

            st.write(
                "However, this relationship does not establish "
                "causation. The findings may not apply to all "
                "proteins because the analysis includes only "
                "21 selected proteins and depends on the STRING "
                "interaction data and selection criteria. "
                "Different proteins, species or biological "
                "conditions may produce different results."
            )

        else:

            st.warning(
                "Not enough valid data for Spearman correlation."
            )

        # FOOTER
        st.divider()
        st.caption(
            "Bioinformatics II | Assignment 1 | "
            "Protein Sequence and Network Analysis"
        )

import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from pathlib import Path
from datetime import datetime

BASE_FOLDER = Path(__file__).resolve().parent.parent
DATA_FOLDER = BASE_FOLDER / "data"
OUTPUT_FOLDER = BASE_FOLDER / "outputs"


def generate_network(dataframe):
    graph = nx.Graph()

    possible_columns = [
        ("preferredName_A", "preferredName_B"),
        ("protein1", "protein2"),
        ("node1", "node2")
    ]

    columns = None

    for first, second in possible_columns:
        if first in dataframe.columns and second in dataframe.columns:
            columns = (first, second)
            break

    if columns is None:
        raise ValueError(
            "Could not identify protein interaction columns."
        )

    first_column, second_column = columns

    score_column = (
        "combined_score"
        if "combined_score" in dataframe.columns
        else "score"
    )

    for _, row in dataframe.iterrows():
        protein_a = row[first_column]
        protein_b = row[second_column]

        if pd.isna(protein_a) or pd.isna(protein_b):
            continue

        score = float(row[score_column])

        # STRING scores may be stored between 0 and 1
        # or between 0 and 1000.
        if score > 1:
            score = score / 1000

        graph.add_edge(
            protein_a,
            protein_b,
            combined_score=score
        )

    return graph


def get_centralities(network_graph):
    degree = nx.degree_centrality(network_graph)
    betweenness = nx.betweenness_centrality(network_graph)
    closeness = nx.closeness_centrality(network_graph)

    try:
        eigenvector = nx.eigenvector_centrality(
            network_graph,
            max_iter=1000,
            weight="combined_score"
        )
    except nx.PowerIterationFailedConvergence:
        eigenvector = {
            node: 0.0 for node in network_graph.nodes()
        }

    pagerank = nx.pagerank(
        network_graph,
        weight="combined_score"
    )

    results = pd.DataFrame({
        "protein": list(network_graph.nodes()),
        "degree_centrality": [
            degree[node] for node in network_graph.nodes()
        ],
        "betweenness_centrality": [
            betweenness[node] for node in network_graph.nodes()
        ],
        "closeness_centrality": [
            closeness[node] for node in network_graph.nodes()
        ],
        "eigenvector_centrality": [
            eigenvector[node] for node in network_graph.nodes()
        ],
        "pagerank": [
            pagerank[node] for node in network_graph.nodes()
        ]
    })

    return results


def main():
    OUTPUT_FOLDER.mkdir(parents=True, exist_ok=True)

    input_files = sorted(
        DATA_FOLDER.glob("RAD51_family_network_*.csv")
    )

    if not input_files:
        raise FileNotFoundError(
            "Network CSV not found. "
            "Run retrieve_network.py first."
        )

    dataframe = pd.read_csv(input_files[-1])

    print("Generating protein interaction network...")

    network_graph = generate_network(dataframe)
    centrality_results = get_centralities(network_graph)

    date = datetime.now().strftime("%Y-%m-%d")

    centrality_file = OUTPUT_FOLDER / (
        f"RAD51_centralities_{date}.csv"
    )

    image_file = OUTPUT_FOLDER / (
        f"RAD51_network_{date}.png"
    )

    centrality_results.to_csv(
        centrality_file,
        index=False
    )

    plt.figure(figsize=(14, 10))

    positions = nx.spring_layout(
        network_graph,
        seed=42,
        weight="combined_score"
    )

    nx.draw_networkx(
        network_graph,
        positions,
        with_labels=True,
        node_size=1200,
        font_size=8,
        node_color="lightblue",
        edge_color="gray"
    )

    plt.title("RAD51 Protein-Protein Interaction Network")
    plt.axis("off")
    plt.tight_layout()
    plt.savefig(image_file, dpi=300)
    plt.close()

    print("\n--------------------------------")
    print("NETWORK ANALYSIS COMPLETED")
    print("--------------------------------")
    print(f"Number of nodes: {network_graph.number_of_nodes()}")
    print(f"Number of edges: {network_graph.number_of_edges()}")

    print(f"\nCentrality results: {centrality_file}")
    print(f"Network image: {image_file}")

    print("\nCentrality table:")
    print(centrality_results.to_string(index=False))


if __name__ == "__main__":
    main()
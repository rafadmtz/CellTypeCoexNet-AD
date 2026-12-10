import pandas as pd
import polars as pl
import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path



def load_matrices(mi_matrix_path, quantiles, nonzero_quantiles=True):
    mi_matrix = pd.read_parquet(mi_matrix_path)
    mi_matrix = mi_matrix.set_index(mi_matrix.columns[0])

    numpy_matrix = mi_matrix.to_numpy().copy()
    i, j = np.triu_indices_from(numpy_matrix, k=1)
    mi_values = numpy_matrix[i, j]

    if nonzero_quantiles:
        thresholds = np.quantile(mi_values[mi_values > 0], quantiles)
    else:
        thresholds = np.quantile(mi_values, quantiles)

    genes = mi_matrix.index.to_numpy()

    return genes, mi_values, i, j, thresholds


def build_network(genes, mi_values, i, j, mi_threshold):
    mask = mi_values > mi_threshold

    G = nx.Graph()
    G.add_nodes_from(genes)
    G.add_weighted_edges_from(
        zip(genes[i[mask]], genes[j[mask]], mi_values[mask])
        )

    return G


def network_metrics(G, quantile, mi_threshold):
    connected = G.subgraph([node for node, degree in G.degree() if degree > 0])

    components = list(nx.connected_components(connected))

    max_component = max(components, key=len)

    metrics = {
        "percentile": quantile,
        "mi_threshold": mi_threshold,
        "connected_nodes": len(connected.nodes),
        "degree0_nodes": len(G.nodes) - len(connected.nodes),
        "edges": len(connected.edges),
        "components": len(components),
        "max_component": round(
            (len(max_component) * 100 / len(connected.nodes)), 2
            ),
        "mean_degree": 2 * len(connected.edges) / len(connected.nodes),
        "node_link_ratio": len(connected.nodes) / len(connected.edges)
    }

    return metrics


def top_edges(G, outpath, group_label, n_top=100):
    sorted_edges = sorted(
        G.edges(data="weight"),
        key=lambda x: x[2],
        reverse=True
        )[:n_top]

    df_edges = pd.DataFrame(
        sorted_edges,
        columns=["gene1", "gene2", "MI"]
    )

    df_edges.to_csv(outpath / f"top{n_top}_edges_{group_label}.csv", index=False)

    return df_edges


def plot_mi_distribution(mi_values, outfigdir, group_label):

    plt.figure(figsize=(8, 5))

    sns.histplot(
        x=mi_values,
        bins=50,
        binrange=(0, 1)
        )

    plt.xlabel("Mutual information")
    plt.ylabel("Frequency")
    plt.yscale("log")
    plt.title(f"MI distribution - {group_label}")

    plt.tight_layout()
    plt.savefig(
        outfigdir / f"MI_distribution_{group_label}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.show()
    plt.close()


def plot_degree_distribution(G, outfigdir, group_label):
    degrees = [degree for node, degree in G.degree()]

    plt.figure(figsize=(8, 5))

    sns.histplot(
        x=degrees,
        discrete=True
        )

    plt.xlabel("Degree")
    plt.ylabel("Frequency")
    plt.yscale("log")
    plt.title(f"Degree distribution - {group_label}")

    plt.tight_layout()
    plt.savefig(
        outfigdir / f"degree_distribution_{group_label}.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()


def consensus_threshold_test(
    mi_matrix_path,
    outpath,
    outfigdir,
    group_label,
    quantiles=(0.99, 0.999, 0.9999, 0.99999),
    n_top=100,
    nonzero_quantiles=True,
    ):
    
    outpath = Path(outpath)
    outfigdir = Path(outfigdir)
    outpath.mkdir(parents=True, exist_ok=True)
    outfigdir.mkdir(parents=True, exist_ok=True)

    genes, mi_values, i, j, thresholds = load_matrices(
        mi_matrix_path, quantiles, nonzero_quantiles
        )

    plot_mi_distribution(mi_values, outfigdir, group_label)

    rows = []
    for quantile, mi_threshold in zip(quantiles, thresholds):
        G = build_network(genes, mi_values, i, j, mi_threshold)

        rows.append(network_metrics(G, quantile, mi_threshold))

        network_label = f"{group_label}_p{round(100 * quantile, 4)}"
        plot_degree_distribution(G, outfigdir, network_label)

    metrics_table = pd.DataFrame(rows)
    metrics_table.to_csv(
        outpath / f"threshold_metrics_{group_label}.csv", index=False
        )
    print(metrics_table)

    G_top = build_network(genes, mi_values, i, j, min(thresholds))
    top = top_edges(G_top, outpath, group_label, n_top)
    print(top)

    return metrics_table, top


def main():
    consensus_dir = Path("output/test/vip_tests/consensus")

    consensus_threshold_test(
        mi_matrix_path=consensus_dir / "Not AD_100_umi0_consensus_mi_matrix.parquet",
        outpath=Path("output/test/vip_tests/threshold_test"),
        outfigdir=Path("output/test/vip_tests/threshold_test/figures"),
        group_label="Not_AD_100_umi0_nonzero",
        nonzero_quantiles=True,
        )


if __name__ == "__main__":
    main()
import polars as pl
import pandas as pd
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from threshold_consensus import network_metrics, load_matrices, build_network, plot_mi_distribution, plot_degree_distribution



def main():
    
    consensus_dir = Path("output/test/vip_tests/consensus")
    
    outpath="output/test/vip_tests/compare_consensus/results_consensus"
    outfigdir="output/test/vip_tests/compare_consensus/figures_consensus"
    outpath = Path(outpath)
    outfigdir = Path(outfigdir)
    outpath.mkdir(parents=True, exist_ok=True)
    outfigdir.mkdir(parents=True, exist_ok=True)
    
    nucleis= [100, 260, 423]

    umis= [0, 1000, 2000]
    
    quantile= 0.9999
    
    rows = []
    
    for nuclei in nucleis:
        for umi in umis:
            
            if nuclei != 100 and umi != 0:
                continue
            
            mi_path= consensus_dir / f"Not AD_{nuclei}_umi{umi}_consensus_mi_matrix.parquet"
            
            genes, mi_values, i, j, thresholds = load_matrices(
                    mi_path, quantile, nonzero_quantiles= True
                    )

            plot_mi_distribution(
                mi_values, 
                outfigdir=outfigdir, 
                group_label=f"Not_AD_{nuclei}_umi{umi}"
                ) 
            
            group_label= f"Not_AD_n{nuclei}_umi{umi}_consensus"
            
            G = build_network(genes, mi_values, i, j, mi_threshold=thresholds)

            rows.append({**network_metrics(G, quantile, thresholds), "Label": group_label})

            network_label = f"{group_label}_p{round(100 * quantile, 4)}"
            plot_degree_distribution(G, outfigdir, network_label)

    metrics_table = pd.DataFrame(rows)
    
    metrics_table.to_csv(
        outpath / f"threshold_metrics_{group_label}.csv", index=False
        )
    
    print(metrics_table)

if __name__ == "__main__":
    main()
import pandas as pd
import numpy as np
import polars as pl
from pathlib import Path
from anndata import AnnData, read_h5ad
from math import comb
from src.utils.numba_mi_calculation import filter_protein_coding_counts, calculate_mi

COUNTS_DIR= "data/processed/counts"
OUTTEST_DIR= "output/test/vip_tests"
MI_DIR = Path(OUTTEST_DIR) / "mi_matrix"
EDGE_DIR = Path(OUTTEST_DIR) / "edgelist"

MI_DIR.mkdir(parents=True, exist_ok=True)
EDGE_DIR.mkdir(parents=True, exist_ok=True)
Path(OUTTEST_DIR).mkdir(parents=True, exist_ok=True)

RNG = np.random.default_rng(42)



def count_nuclei_per_donor(obs, subclass, min_UMIs):
    
    nuclei = obs[
        (obs["Subclass"] == subclass)
        & (obs["Number of UMIs"] >= min_UMIs)
    ]
    
    return nuclei["donor_id"].value_counts()



def filter_counts(df_counts, rng, min_vip=100, n_donors=6, subsamples=10):

    df_filtered = df_counts[df_counts["Vip"] >= min_vip]

    samples = {}

    for condition in df_filtered["ADNC"].unique():

        donor_ids = (
            df_filtered.loc[df_filtered["ADNC"] == condition, "donor_id"]
            .unique()
        )

        if comb(len(donor_ids), n_donors) < subsamples:
            print(f"{condition}: only {len(donor_ids)} donors")
            continue

        unique_combs = set()
        while len(unique_combs) < subsamples:
            donors = rng.choice(donor_ids, size=n_donors, replace=False)
            unique_combs.add(tuple(sorted(donors)))

        samples[condition] = [list(c) for c in sorted(unique_combs)]

    return samples



def compute_networks(samples, adata, subclass, min_UMIs, n_nuclei, coding_list):
    
    subsample_names= {}
    
    for condition, subsamples in samples.items():
        
        subsample_names[condition] = []
        
        for i, donors in enumerate(subsamples, start=1):

            name = f"{condition}_sub{i}"
            
            run_name = f"{name}_{n_nuclei}_umi{min_UMIs}"
            
            subsample_names[condition].append(name)
            
            subsample_adata = adata[
                (
                    adata.obs["donor_id"].isin(donors)
                )
                & (adata.obs["Subclass"] == subclass)
                & (adata.obs["Number of UMIs"] >= min_UMIs),
                :
            ].to_memory()
                
            selected_nuclei=[]
                
            for donor in donors:    
                
                selected_nuclei.extend(
                    RNG.choice(
                    subsample_adata.obs[subsample_adata.obs["donor_id"]==donor].index, 
                    size=n_nuclei, 
                    replace=False
                    )
                )
                
            subsample_adata = subsample_adata[selected_nuclei].copy()
            
            counts = pd.DataFrame(
                subsample_adata.X.toarray().T,
                index=subsample_adata.var["feature_name"],
                columns=subsample_adata.obs_names
                )
            
            coding_counts = filter_protein_coding_counts(
                counts=counts,
                protein_coding=coding_list,
                outpath=f"{OUTTEST_DIR}/{run_name}_vip_counts.tsv",
                subsample=name
                )
            
            
            print(condition)
            print(run_name)
            print(donors)
            print("calculating MI...")
            
            calculate_mi(
                count_path=f"{OUTTEST_DIR}/{run_name}_vip_counts.tsv",
                mi_outpath=MI_DIR / f"{run_name}_mi_matrix.parquet",
                edgelist_outpath=EDGE_DIR / f"{run_name}_edgelist.parquet"
                )
            
    return subsample_names



def build_consensus(subsample_names, n_nuclei, min_UMIs):
    
    consensus={}
    counts={}
    
    for condition, subsamples in subsample_names.items():
        
        gene_universe = set()

        for name in subsamples:

            sub_matrix_back = pl.scan_parquet(
                MI_DIR / f"{name}_{n_nuclei}_umi{min_UMIs}_mi_matrix.parquet"
            )

            genes = sub_matrix_back.collect_schema().names()[1:]
            gene_universe.update(genes)

        gene_universe.discard("Unnamed: 0")
        gene_universe = sorted(gene_universe)
        
        gene_to_idx = {gene: i for i, gene in enumerate(gene_universe)}
        
        consensus_matrix= np.zeros(
            (len(gene_universe), len(gene_universe)), 
            dtype=np.float32
            )
        
        count_matrix = np.zeros(
            (len(gene_universe), len(gene_universe)),
            dtype=np.int8
            )
        
        for name in subsamples:
            
            sub_matrix = pl.read_parquet(
                MI_DIR / f"{name}_{n_nuclei}_umi{min_UMIs}_mi_matrix.parquet"
            )
            
            sub_matrix = (
                sub_matrix
                .filter(pl.col(sub_matrix.columns[0]) != "Unnamed: 0")
                .drop("Unnamed: 0", strict=False)
            )
            
            genes_row = sub_matrix.to_series(0).to_list()
            genes_col = sub_matrix.columns[1:]

            idx_row = [gene_to_idx[gene] for gene in genes_row]
            idx_col = [gene_to_idx[gene] for gene in genes_col]
            
            values = sub_matrix.select(genes_col).to_numpy().astype(np.float32)
            
            consensus_matrix[np.ix_(idx_row, idx_col)] += values
            count_matrix[np.ix_(idx_row, idx_col)] += values > 0
            
        consensus_matrix /= len(subsamples)
        
        np.fill_diagonal(consensus_matrix, 0)
        np.fill_diagonal(count_matrix, 0)
        
        consensus_df = pl.from_numpy(consensus_matrix, schema=gene_universe)
        consensus_df = consensus_df.insert_column(0, pl.Series("", gene_universe))
        
        count_df = pl.from_numpy(count_matrix, schema=gene_universe)
        count_df = count_df.insert_column(0, pl.Series("", gene_universe))
        
        consensus[condition] = consensus_df
        counts[condition] = count_df
        
    return consensus, counts



def save_consensus(consensus, counts, n_nuclei, min_UMIs, outpath):
    
    for condition in consensus:
        
        consensus[condition].write_parquet(
            Path(outpath) / f"{condition}_{n_nuclei}_umi{min_UMIs}_consensus_mi_matrix.parquet"
            )
        
        counts[condition].write_parquet(
            Path(outpath) / f"{condition}_{n_nuclei}_umi{min_UMIs}_consensus_count_matrix.parquet"
            )
    


def main():
    
    n_nuclei = [100, 260, 423]
    
    umis = [0, 1000, 2000]
    
    runs = []
    
    for umi in umis:
        runs.append((n_nuclei[0], umi))
        
    for n in n_nuclei[1:]:
        runs.append((n, umis[0]))
    
    df_counts = pd.read_csv(f"{COUNTS_DIR}/subclasses_counts_by_donor.csv")
    
    annotation = pd.read_csv("data/raw/gene_annotation_from_anndata.csv")
    protein_coding_list = annotation.loc[
        annotation["gene_biotype"] == "protein_coding", "gene_name"
    ].to_list()
    
    adata = read_h5ad("data/raw/MTG_snRNAseq.h5ad", backed="r")
    
    eligible_donors = set(df_counts["donor_id"])
    
    for n, umi in runs:
        
        nuclei_per_donor = count_nuclei_per_donor(adata.obs, "Vip", umi)
        
        eligible_donors &= set(nuclei_per_donor[nuclei_per_donor >= n].index)
    
    df_counts = df_counts[df_counts["donor_id"].isin(eligible_donors)]
    
    print(df_counts.groupby("ADNC")["donor_id"].nunique())
    
    samples = filter_counts(
        df_counts, 
        rng=RNG, 
        min_vip=n_nuclei[0], 
        n_donors=6, 
        subsamples=10
        )
    
    consensus_dir = Path(OUTTEST_DIR) / "consensus"
    consensus_dir.mkdir(parents=True, exist_ok=True)
    
    for n, umi in runs:
        
        subsample_names = compute_networks(
            samples=samples,
            adata=adata,
            subclass="Vip",
            min_UMIs=umi,
            n_nuclei=n,
            coding_list=protein_coding_list
            )
        
        consensus, counts = build_consensus(subsample_names, n, umi)
        
        save_consensus(consensus, counts, n, umi, outpath=consensus_dir)
    
    adata.file.close()


    
if __name__ == "__main__":
    main()
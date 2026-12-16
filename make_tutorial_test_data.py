"""
make_tutorial_test_data.py
Creates a small, stratified subsample of the Henderson (GSE137720-derived)
mouse liver dataset, small enough to commit directly to the GitHub repo,
for a worked end-to-end tutorial a new user can run to verify their
install works.

Stratifies by BOTH condition (Healthy/Acute_CCl4/Chronic_CCl4) and
leiden cluster, so the small test set still has some real structure to
annotate - a pure random sample could accidentally miss entire clusters.
"""

import scanpy as sc
import numpy as np

INPUT_PATH = r"C:\Users\ajaym\PyCharmMiscProject\Research_2026\henderson_output\henderson_mouse_liver.h5ad"
OUTPUT_PATH = r"C:\Users\ajaym\PyCharmMiscProject\Research_2026\annotation wrapper\tutorial_data\tutorial_test_data.h5ad"

N_CELLS_PER_GROUP = 15  # per (condition, cluster) combination - keep total small

print(f"Loading {INPUT_PATH}...")
adata = sc.read_h5ad(INPUT_PATH)
print(f"  {adata.n_obs} cells x {adata.n_vars} genes")

np.random.seed(42)  # reproducible tutorial data

sampled_indices = []
for condition in adata.obs["condition"].unique():
    for cluster in adata.obs["leiden_r05"].unique():
        mask = (adata.obs["condition"] == condition) & (adata.obs["leiden_r05"] == cluster)
        group_indices = np.where(mask)[0]
        n_sample = min(N_CELLS_PER_GROUP, len(group_indices))
        if n_sample > 0:
            chosen = np.random.choice(group_indices, size=n_sample, replace=False)
            sampled_indices.extend(chosen)

sampled_indices = sorted(set(sampled_indices))
print(f"\nSampled {len(sampled_indices)} cells across "
      f"{adata.obs['condition'].nunique()} conditions x "
      f"{adata.obs['leiden_r05'].nunique()} clusters")

test_adata = adata[sampled_indices].copy()

print(f"\nFinal test dataset: {test_adata.n_obs} cells x {test_adata.n_vars} genes")
print(f"Condition distribution:\n{test_adata.obs['condition'].value_counts()}")

import os
os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
test_adata.write(OUTPUT_PATH)
print(f"\nSaved {OUTPUT_PATH}")
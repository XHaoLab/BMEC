import pyVIA.core as via
import scanpy as sc
import pandas as pd
import umap
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np

adata = sc.read_h5ad("Anndata.h5ad")
df_ids = pd.read_csv("Anndata_id.csv", delimiter=",")

true_label = df_ids['group_id'].tolist()
ncomps, knn, random_seed, dataset  = 50, 30, 2, 'toy'
root_user = [0]
v0 = via.VIA(adata.obsm['X_pca'][:, 0:ncomps], true_label, knn=knn, too_big_factor=0.4, preserve_disconnected=True, dataset='group', random_seed=random_seed,root_user=root_user)
v0.run_VIA()

embedding = adata.obsm['X_umap']
grouping = adata.obs['cell_type']
group_color_map = {
    "cell_type_names" : "colors"
}
group_colors = grouping.map(group_color_map)
via.via_streamplot(v0, embedding, scatter_size=0.5)
plt.scatter(embedding[:, 0], embedding[:, 1], marker='o', c=group_colors, s=0.5)
plt.axis('equal')
plt.savefig("VIA.pdf", dpi=300, format="pdf", bbox_inches='tight')

pt = v0.single_cell_pt_markov
cell_names = adata.obs_names
df = pd.DataFrame(pt, index=cell_names, columns=["Pseudotime"])
df.to_csv('Pseudotime.csv')
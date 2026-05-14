#Read in seurat files for scVelo
#Changed the resolution to 0.3 in order to have only 10 clusters - as is the case w/ UMAP w/ EA + FU timepoints
import scvelo as scv
import anndata
from scipy import io
from scipy.sparse import coo_matrix, csr_matrix
import numpy as np
import os
import pandas as pd
import scanpy as sc
import warnings
import loompy
import hnswlib as hnsw
import sys

warnings.filterwarnings('ignore')
###NOTE::
#Change RNA_snn_res.0.5 to Final_Label after to make it work witin the shinyApp pipeline
####
parent_directories = [sys.argv[1]]

print(parent_directories)

# load sparse matrix:
X = io.mmread("counts.mtx")

# create anndata object
adata = anndata.AnnData(
    X=X.transpose().tocsr()
)

# load cell metadata:
cell_meta = pd.read_csv("metadata.csv")

# load gene names:
with open("gene_names.csv", 'r') as f:
    gene_names = f.read().splitlines()

# set anndata observations and index obs by barcodes, var by gene names
adata.obs = cell_meta
adata.obs.index = adata.obs['barcode']
adata.var.index = gene_names

# load dimensional reduction:
pca = pd.read_csv("pca.csv")
pca.index = adata.obs.index

# set pca and umap
adata.obsm['X_pca'] = pca.to_numpy()
adata.obsm['X_umap'] = np.vstack((adata.obs['UMAP_1'].to_numpy(), 
                                  adata.obs['UMAP_2'].to_numpy())).T

# plot a UMAP colored by sampleID to test:
sc.pl.umap(adata, color=['RNA_snn_res.0.5'], frameon=False, save=True)

# save dataset as anndata format
adata.write('my_data.h5ad')

# reload dataset
adata = sc.read_h5ad('my_data.h5ad')

#load the loom files::
#load additional libraries
import cellrank as cr
from glob import glob

# Setting verbosity and plot parameters
scv.settings.verbosity = 3
scv.settings.set_figure_params('scvelo', facecolor='white', dpi=100, frameon=False)
cr.settings.verbosity = 2

# Load the primary h5ad data file
adata = sc.read_h5ad('my_data.h5ad')

# Define the directories to search for subdirectories
# parent_directories = [sys.argv[1]]

# Gather loom files from directories that match the pattern
loom_files = []
for parent_dir in parent_directories:
    loom_files.extend(glob(os.path.join(parent_dir, '**', '*.loom'), recursive=True))

print('parent_dir')
print(parent_dir)
print('loom_files')
print(loom_files)

# Load and process each loom file
loom_data_list = []
for idx, loom_file in enumerate(loom_files):
    # Read loom file directly with anndata
    ldata = anndata.read_loom(loom_file)
    
    # Make variable names unique
    ldata.var_names_make_unique()
    
    # Rename barcodes to make them unique across samples
    barcodes = [bc.split(':')[1] for bc in ldata.obs.index.tolist()]
    unique_suffix = f"_{10 + idx}"  # Dynamically create a suffix
    barcodes = [bc[:-1] + unique_suffix for bc in barcodes]
    ldata.obs.index = barcodes
    
    # Add processed loom data to the list
    ldata.var_names_make_unique()
    loom_data_list.append(ldata)

#print(loom_data_list)
# Concatenate all loom datasets
ldata = loom_data_list[0].concatenate(loom_data_list[1:])
print('ldata done')
# Merge the concatenated loom data with the main adata object
adata = scv.utils.merge(adata, ldata)

# Plot UMAP to check cell types
sc.pl.umap(adata, color='RNA_snn_res.0.5', frameon=False, legend_loc='on data', 
           title='', save='_celltypes.pdf')
print('celltypes umap done')

#### added
max_cells = min(adata.n_obs, 20000)

adata = adata[np.random.choice(adata.n_obs, size=max_cells, replace=False), :]

scv.pp.filter_and_normalize(adata, min_shared_counts=30, n_top_genes=2000)

#MODIFIED THIS SECTION::
sc.pp.pca(adata)
print("neighbors")
sc.pp.neighbors(adata, n_pcs=20, n_neighbors=30)
print("neighbors")
scv.pp.moments(adata, n_pcs=None, n_neighbors=None, method="hnsw") #None, None, method = hnsw
print("moments")
scv.tl.recover_dynamics(adata)#, n_jobs = 4)
print('finished velocity1')

####
scv.tl.velocity(adata, mode='stochastic') #mode = "stochastic"
scv.tl.velocity_graph(adata)#, n_jobs = 4)
#added this line too::
scv.tl.recover_latent_time(adata)
print('finished velocity2')
scv.pl.velocity_embedding_grid(adata, basis='umap', color='RNA_snn_res.0.5', 
                               save='embedding_grid.pdf', title='', scale=0.25)
scv.pl.velocity_embedding_stream(adata, basis='umap', color="RNA_snn_res.0.5", 
                                 save='embedding_stream.pdf', title='')

#Look at splicing dynamics for genes of interest::
# scv.pl.scatter(
#     adata,
#     ['GZMB', 'GZMH', 'IFNG','IL32', 'XCL1', 'XCL2'], 
#     color=['RNA_snn_res.0.5'], 
#     save='scatter_cytoGenes.pdf', 
#     add_outline=True
# )

##Look at Naive + Memory gene profiles to deduce if transition is an artifact:
# adata_cm_subset = adata[adata.obs['RNA_snn_res.0.5'] == 0]
# adata_naive_subset = adata[adata.obs['RNA_snn_res.0.5'] == 9]

# Plot scatter plot for the subsetted data
# scv.pl.scatter(
#     adata_cm_subset,
#     ['EOMES', 'CCR7', 'IL7R','LEF1', 'SELL', 'CD28'], 
#     color=['RNA_snn_res.0.5'], 
#     save='scatter_memoryAndNaive_genes_cluster_cm.pdf', 
#     add_outline=True
# )
# #Now same thing for naive subset::
# scv.pl.scatter(
#     adata_naive_subset,
#     ['EOMES', 'CCR7', 'IL7R', 'LEF1', 'SELL', 'CD28'], 
#     color=['RNA_snn_res.0.5'], 
#     save='scatter_memoryAndNaive_genes_cluster_naive.pdf', 
#     add_outline=True
# )

###It is improtant to identify genes that may help explain the resulting vector field 
#and inferred lineages. To do so, we can test which genes have cluster-specific differential 
#velocity expression, being siginificantly higher/lower compared to the remaining population.
scv.tl.rank_velocity_genes(adata, groupby='RNA_snn_res.0.5', min_corr=.3)

df = pd.DataFrame(adata.uns['rank_velocity_genes']['names'])
#save this file:
df.to_csv("./rank_velocity_genes.csv", index=False)

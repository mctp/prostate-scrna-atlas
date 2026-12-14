# A harmonized single-cell RNA-seq atlas of human localized and metastatic prostate cancers and benign tissues: code

This repository holds the code of the main processing steps that made the atlas files deposited at Zenodo. The scripts do not run end to end without the steps and inputs listed under [Not included](#not-included).

## Article, data and citation

- Article: Data Descriptor submitted to Scientific Data.
- Data: Zenodo, https://doi.org/10.5281/zenodo.19500694.
- Code: release v1.2.0 of this repository, archived at Zenodo (all versions: https://doi.org/10.5281/zenodo.24514745).
- Repository: https://github.com/mctp/prostate-scrna-atlas

If you use this code or the data, cite the article and both Zenodo deposits.

## Scripts

The scripts in `pipeline/` that are run directly are listed below in run order, grouped by step. Folders are relative to `pipeline/`, and environment names refer to folders in `env/`. Every script except `verbatim_functions.R` opens with a header note.

**1. QC and cell-type annotation** (`r433` unless noted)

- `02_qc/swap/check_barcode_sharing.py`: tests excess barcode sharing between GEM wells (Python 3 with h5py and scipy, versions not recorded)
- `02_qc/swap/04_swappeddrops_study.R`: removes barcode-swapped molecules
- `03_annotation/per_sample/01_qc_doublets.R`: applies cell QC and calls doublets in one sample
- `03_annotation/per_sample/02_cluster_annotate.R`: clusters one sample and labels the clusters with SingleR (loads `verbatim_functions.R` and `helpers.R`)
- `02_qc/recall/03_recall_qc_classify.R`: in the four studies with barcode swapping, takes the cells that emptyDrops called again and applies cell QC
- `02_qc/recall/04_doublets_cluster_annotate.R`: calls doublets in one sample of those studies, then clusters its cells and labels the clusters
- `02_qc/recall/04b_restored_cells.R`: same, for samples with cells that the first atlas version removed and the authors restored after review
- `02_qc/soupx/01_soupx_unit.R`: estimates the ambient-RNA fraction (SoupX) without correcting counts

**2. Copy number** (`08_copy_number/`)

- `01_pseudobulks.py`: sums raw counts into one pseudobulk per luminal cluster (`cluster_id`, 815) and per sample and non-luminal atlas cell type (`python311`)
- `02_pseudobulk_rds.R`: packs them into `pseudobulk_all_cells.rds` (`r413`)
- `03_pseudobulk_cnv_pipeline.R` (written by Yuping Zhang): computes the CNV score of each luminal cluster (`cluster_cnv_score`). Run for the article with R 4.4.0 (`env/r440_cnv`). A rerun from the deposited files, with the package versions of `python311`, `r413` and `env/r440_cnv`, gave the same `cluster_cnv_score` for all 809 scored clusters.

**3. Luminal labeling rule** (`07_luminal_labels/`)

- `ar_ne_codetection.R`: computes the fraction of each mCRPC luminal cluster's cells with AR or KLK3 detected together with CHGA, CHGB or SYP (co-detection; `r433`)
- `luminal_labels.py`: applies the article's labeling rule (Table 3) to the per-cluster values of the deposited `luminal_cells_metadata.csv`. Its `luminal_subgroup` and `label_rule_step` equal the deposited ones for all 147,666 cells (`python311`).

**4. Integration** (`05_integration/`)

- `allcells/03_run_python_integration.py`: integrates all cells and runs scib-metrics (`python311`, loads `umap_sigma_fix.py`)
- `luminal/02_r_seurat_luminal.R`: runs Seurat CCA, RPCA and Harmony (`r440_seurat`)
- `luminal/03_run_python_integration.py`: integrates luminal cells and runs scib-metrics (`python311`, loads `umap_sigma_fix.py`)

**5. Benchmark** (`06_benchmark/`, `python311`)

- `R1_rescore_scib.py`: scores the seed-0 luminal embeddings on the deposited `luminal_subgroup` labels (loads `umap_sigma_fix.py`)
- `04_scib_tables_figures.py`: makes the score tables and diagnostic plots

**6. CELLxGENE conversion** (`13_cellxgene/`, `cxg`)

- `convert_to_cellxgene.py`: converts the all-cell and luminal objects to CELLxGENE schema 7.1.0 (loads `cxg_mappings.py`)

### Notes

- `verbatim_functions.R` holds three functions copied unchanged from the code of the first atlas version (see Not included).
- `umap_sigma_fix.py` corrects a sigma = inf from umap-learn 0.5.9.post2 with numba 0.62.1.
- For release v1.0, we edited only text, such as comments, messages, file names, paths and text written into outputs. These edits change no cell's label and do not change which cells are kept or removed.
- The README of release v1.1.0 lists the changes up to that release. The release notes on GitHub and Zenodo list later changes.
- `<LEIDEN_ENV>` is the folder of a conda environment with leidenalg 0.10.2 and python-igraph 0.11.8, which `env/` does not record.
- `04_doublets_cluster_annotate.R` and `04b_restored_cells.R` check the md5 of `verbatim_functions.R`. To run them with the released file, replace 35609a43c33765adf8123294db7914da with 568d299a151c8e1b1e0a5ed9ed189c41 in both.

## Not included

Steps and inputs not in this repository include the following.

- Cell Ranger runs and outputs, the 10x Genomics reference GRCh38-2020-A and the five SingleR reference objects
- the first atlas version, built before cells were called again, with its objects, cell metadata and per-sample processing
- `00_env.R`, `libraries.R`, `basic.info.rds` and `01_prepare_inputs.py`
- the swap removal on all barcodes and the emptyDrops runs that called cells again, and the steps run for some samples only, which the script headers name
- the merging that made the luminal clusters, the cutoffs of `luminal_labels.py` and its per-cluster values other than the CNV score and the co-detection share
- the luminal scANVI retraining, the authors' label and removal decisions after review, and the writing of the deposited integrated objects and tables
- metadata curation, gene-set selection, the comparison with the original papers' labels, the other CELLxGENE steps and the code of the article figures

## Software environments

`env/` records six environments, and `env/versions_summary.tsv` lists their key versions. Cell Ranger 7.1.0 (GRCh38-2020-A) made the count matrices, after bamtofastq (1.4.1 where recorded) for BAM input. We did not test the restore commands below.

```bash
# env/python311 (Python 3.11.1)
python3.11 -m venv human_sc && . human_sc/bin/activate
python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cpu torch==2.5.1+cpu
python -m pip install --no-deps -r env/python311/requirements.txt
# env/cxg (Python 3.11.17, cellxgene-schema package 7.1.1)
conda env create --file env/cxg/environment.yml
```

```r
install.packages("renv", repos = "https://cloud.r-project.org")
# in env/r413/ with R 4.1.3 (Bioconductor 3.14)
renv::restore(lockfile = "renv.lock")
# in env/r433/ with R 4.3.3
renv::restore(lockfile = "renv.lock", exclude = "ifnb.SeuratData")
# in env/r440_seurat/ with R 4.4.0
renv::restore(lockfile = "renv.lock", exclude = c("bluster", "BayesPrism", "panc8.SeuratData"))
# in env/r440_cnv/ with R 4.4.0 (Bioconductor 3.19)
renv::restore(lockfile = "renv.lock")
```

renv cannot restore the excluded packages as recorded, and these scripts do not load them. The `env/r433` lockfile does not list Matrix, which comes with R 4.3.3.

## Loading the deposited files

The data deposit's README.md describes each file and how to read its tables.

Python, with anndata 0.12.4:

```python
import anndata as ad

lum = ad.read_h5ad("luminal_cells_integrated.h5ad")
print(list(lum.obsm))  # embedding and UMAP keys
allc = ad.read_h5ad("all_cells_integrated.h5ad", backed="r")  # X stays on disk
```

R, with SingleCellExperiment 1.24.0 and zellkonverter 1.17.0:

```r
library(SingleCellExperiment)
library(zellkonverter)

lum <- readH5AD("luminal_cells_integrated.h5ad", reader = "R")  # assay "X": raw counts
reducedDimNames(lum)  # embedding and UMAP keys
allc <- readH5AD("all_cells_integrated.h5ad", reader = "R", use_hdf5 = TRUE)  # counts stay on disk
```

## License

MIT (`LICENSE`).

## Contact

Open an issue in this repository or contact Hanbyul Cho (@hanbyulcho).

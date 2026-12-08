# EVmap

This repo is the official implementation of **“EVmap enables spatially resolved sensitive sequencing of small extracellular vesicles via in-tissue barcoding.”**

It contains code for spatial sEV decoding, three-dimensional reconstruction of sEV and H&E data, and integrated spatial transcriptomic analysis of oral squamous cell carcinoma (OSCC).

## Repository contents

- `Decoding/EVmap_decoding.py`: decode antibody, XYZ-barcode and UMI sequencing reads and generate spatial sEV maps.
- `Decoding/EVmap_saturation.py`: optional subsampling to approach a target UMI duplication rate.
- `Decoding/EVmap_subsampling.py`: randomly subsample a gzipped FASTQ file.
- `Decoding/EVmap_XY_barcode.txt`: X/Y barcode table for the 50 × 50 array.
- `Spatial_analysis/EVmap_EV_upstream_step1.py`: convert a 50 × 50 EV matrix, tissue image, and alignment JSON into AnnData and Visium-compatible spatial files.
- `Spatial_analysis/EVmap_EV_levels_step2.ipynb`: transform EV signals and assign EV levels.
- `Spatial_analysis/EVmap_ST_EV_levels_step3.ipynb`: match EV and ST barcodes and transfer EV annotations.
- `Spatial_analysis/EVmap_clustering.ipynb`: human OSCC and mouse multi-organ spatial transcriptomic clustering.
- `Spatial_analysis/EVmap_CARD.R`: CARD deconvolution using a GSE234933-derived single-cell reference.
- `Spatial_analysis/EVmap_multiorgan_deconvolution.R`: mouse multi-organ CARD template; the kidney version is retained, and input paths can be changed for other organs.
- `Spatial_analysis/EVmap_CellChat.R`: region-specific CellChat and APP–CD74 analyses.
- `3D_reconstruction/`: EV and H&E slice alignment, interpolation, cross-sectional visualization, and plotting; final 3D rendering was performed in ImageJ.

## Installation

Python 3.9 or later is recommended.

```bash
pip install -r requirements.txt
```

For the R scripts, install the packages loaded at the beginning of each script.

## Usage

### Spatial sEV decoding

```bash
python EVmap_pipeline.py plot_heatmap -in brain_Z9_E.fastq.gz -l 0 -z z_9 -ab mCD81 -s CD81.pdf -xy XY_barcode.txt -f -json brain_Z9_E.json -bs True
```
For optional saturation-based subsampling:

```bash
python EVmap_auto_dup_adjuster.py brain_Z9_E.fastq.gz
python EVmap_split_fastq_by_reads.py brain_Z9_E.fastq.gz 
```

### Integrated ST–sEV analysis

The spatial-analysis scripts, notebooks, and R scripts retain the original input/output paths, parameter assignments, and analysis settings. Check the existing paths before running them on a local computer. The numbered EV workflow runs from `EVmap_EV_upstream_step1.py` to `EVmap_EV_levels_step2.ipynb` and then `EVmap_ST_EV_levels_step3.ipynb`.

The OSCC single-cell reference is derived from [GSE234933](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234933). Raw sequencing data, patient-derived files, and reference matrices are not included.

### 3D reconstruction

The scripts retain the original input/output paths and processing settings. The main EV workflow is `EVmap_EV_heatmap.py` → `EVmap_EV_alignment.py` → `EVmap_EV_interpolation.py`. The H&E region workflow is `EVmap_HE_segmentation.py` → `EVmap_HE_region_interpolation.py` → `EVmap_HE_reconstruction.py`; `EVmap_HE_interpolation.py` performs optical-flow interpolation of aligned images.

`EVmap_resize.py` prepares resized PNG stacks, and the remaining scripts generate cross-sectional profiles and the color bar. Import the resulting PNG stacks into ImageJ for final 3D reconstruction and rendering. Interpolated images are synthetic intermediate slices, not additional experimental sections.

## Citation

Please cite the EVmap manuscript. The formal citation will be added after publication.

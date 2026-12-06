# -*- encoding: utf-8 -*-
#!/usr/bin/env python

import os
import sys
import argparse
import pandas as pd
import cv2
import json
import h5py
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("agg")
from scipy.sparse import csr_matrix
import anndata as ad

parser = argparse.ArgumentParser()
parser.add_argument('--outdir', help='outdir', default='.')
parser.add_argument('--img', help='img (tissue_image.tif)', required=True)
parser.add_argument('--sample', help='sample name', default='Sheet1')
parser.add_argument('--matrix', help='matrix.txt file', required=True)
parser.add_argument('--alignment', help='alignment.json file', required=True)
args = parser.parse_args()

def read_matrix_txt(matrix_file):
    """Read matrix.txt, which is a 50x50 expression matrix."""
    print(f"Reading matrix from {matrix_file}")
    
    # Read the matrix
    matrix_df = pd.read_csv(matrix_file, sep='\t', header=None)
    
    # If the first column is an index, adjust accordingly
    if matrix_df.shape[1] == 50:
        # Already a 50x50 matrix
        pass
    elif matrix_df.shape[1] == 51:
        # The first column is the row index
        matrix_df = matrix_df.iloc[:, 1:]
    
    print(f"Loaded matrix with shape: {matrix_df.shape}")
    return matrix_df

def read_alignment_json(alignment_file):
    """Read alignment.json and extract the coordinate information for each spot."""
    print(f"Reading alignment from {alignment_file}")
    with open(alignment_file, 'r', encoding='utf-8') as f:
        alignment_data = json.load(f)
    
    spots_data = []
    for spot in alignment_data['spots']:
        spot_info = {
            'barcode': spot.get('barcode', ''),
            'x': float(spot.get('x', 0)),
            'y': float(spot.get('y', 0)),
            'row': int(spot.get('row', 0)),
            'col': int(spot.get('col', 0)),
            'tissue': spot.get('tissue', 'False') == 'True'
        }
        spots_data.append(spot_info)
    
    df_coords = pd.DataFrame(spots_data)
    print(f"Loaded coordinates for {len(df_coords)} spots")
    print(f"Row range: {df_coords['row'].min()}-{df_coords['row'].max()}")
    print(f"Col range: {df_coords['col'].min()}-{df_coords['col'].max()}")
    
    return df_coords

def create_adata_from_matrix_and_coords(matrix_df, coords_df):
    """
    Create an AnnData object from the expression matrix and coordinates.
    matrix_df: 50x50 matrix, where rows correspond to array rows and columns to array columns
    coords_df: contains the coordinate information for each spot
    """
    # Get unique rows and columns
    rows = sorted(coords_df['row'].unique())
    cols = sorted(coords_df['col'].unique())
    
    print(f"Unique rows: {len(rows)}, Unique cols: {len(cols)}")
    
    # Collect the expression value of each spot, keeping only spots within the tissue
    expression_data = []
    barcodes = []
    array_rows = []
    array_cols = []
    tissue_status = []
    spatial_coords = []  # Used for obsm['spatial']
    
    for idx, spot in coords_df.iterrows():
        # Keep only spots within the tissue
        if not spot['tissue']:
            continue
            
        row_idx = spot['row'] - 1  # Convert to 0-based index
        col_idx = spot['col'] - 1
        
        # Ensure the indices are within range
        if row_idx < matrix_df.shape[0] and col_idx < matrix_df.shape[1]:
            expr_value = matrix_df.iloc[row_idx, col_idx]
        else:
            expr_value = 0
        
        expression_data.append(expr_value)
        barcodes.append(spot['barcode'])
        array_rows.append(spot['row'])
        array_cols.append(spot['col'])
        tissue_status.append(1)  # All retained spots are within the tissue
        # Spatial coordinates: need to be in (x, y) format; 10X Visium typically uses pixel coordinates
        spatial_coords.append([spot['x'], spot['y']])
    
    # Create AnnData
    X = np.array(expression_data).reshape(-1, 1)
    
    # Create obs with all required columns
    obs = pd.DataFrame(index=barcodes)
    obs['in_tissue'] = tissue_status
    obs['array_row'] = array_rows
    obs['array_col'] = array_cols
    
    # Create var
    var = pd.DataFrame(index=['EGFR'])
    var['gene_ids'] = ['ENSG00000146648']  # Gene ID of EGFR
    var['feature_types'] = ['Gene Expression']
    var['genome'] = ['hg38']
    
    # Create the AnnData object
    adata = ad.AnnData(X=X.astype(np.float32), obs=obs, var=var)
    
    # Add obsm['spatial']
    adata.obsm['spatial'] = np.array(spatial_coords)
    
    # Add uns['spatial'] containing image and scale factor information
    # Note: a placeholder is created here and will be updated later in the MakeSpatial function
    adata.uns['spatial'] = {
        args.sample: {
            'images': {},
            'scalefactors': {}
        }
    }
    
    print(f"Created AnnData with shape: {adata.shape}")
    print(f"Number of tissue spots: {len(adata)}")
    print(f"Obs columns: {adata.obs.columns.tolist()}")
    print(f"Obsm keys: {adata.obsm.keys()}")
    
    return adata

def update_adata_with_spatial_info(adata, img_path, outdir, sample):
    """Update the spatial information (uns['spatial']) in the AnnData object."""
    img = cv2.imread(img_path)
    if img is None:
        raise ValueError(f"Cannot read image from {img_path}")
    
    # Compute the scale factors
    y, x = img.shape[:2]
    
    # Compute the spot diameter
    if len(adata.obs) > 1:
        # Use the difference in x coordinates between the first two spots as the diameter
        x_sorted = sorted(adata.obsm['spatial'][:, 0])
        if len(x_sorted) >= 2:
            spot_diameter = int((x_sorted[1] - x_sorted[0]))
        else:
            spot_diameter = 50
    else:
        spot_diameter = 50
    
    if y >= x:
        tissue_hires_scalef = 2000 / y
        tissue_lowres_scalef = 600 / y
    else:
        tissue_hires_scalef = 2000 / x
        tissue_lowres_scalef = 600 / x
    
    # Update uns['spatial']
    adata.uns['spatial'][sample] = {
        'images': {
            'hires': cv2.cvtColor(cv2.resize(img, (0, 0), fx=tissue_hires_scalef, fy=tissue_hires_scalef), cv2.COLOR_BGR2RGB),
            'lowres': cv2.cvtColor(cv2.resize(img, (0, 0), fx=tissue_lowres_scalef, fy=tissue_lowres_scalef), cv2.COLOR_BGR2RGB)
        },
        'scalefactors': {
            'tissue_hires_scalef': tissue_hires_scalef,
            'tissue_lowres_scalef': tissue_lowres_scalef,
            'fiducial_diameter_fullres': spot_diameter + 30,
            'spot_diameter_fullres': spot_diameter
        }
    }
    
    print(f"Updated adata.uns['spatial'] for sample: {sample}")
    return adata

def MakeSpatial(img_path, adata, outdir, sample):
    """Create a spatial data folder in 10X Visium format."""
    img = cv2.imread(img_path)
    if img is None:
        raise ValueError(f"Cannot read image from {img_path}")
    
    # Create the output directory
    Path(f"{outdir}/{sample}/outs/spatial").mkdir(exist_ok=True, parents=True)
    
    # Save the original image
    cv2.imwrite(f"{outdir}/{sample}/outs/spatial/tissue_fullres_image.png", img)
    
    # Create the tissue positions file from adata
    df = pd.DataFrame({
        'in_tissue': adata.obs['in_tissue'].values,
        'array_row': adata.obs['array_row'].values,
        'array_col': adata.obs['array_col'].values,
        'pxl_row_in_fullres': adata.obsm['spatial'][:, 1],  # y coordinate
        'pxl_col_in_fullres': adata.obsm['spatial'][:, 0]   # x coordinate
    }, index=adata.obs_names)
    
    # Reorder the columns according to the 10X Visium format
    df = df[['in_tissue', 'array_row', 'array_col', 'pxl_row_in_fullres', 'pxl_col_in_fullres']]
    
    # Sort
    df = df.sort_values(by=['array_row', 'array_col'])
    
    # Save the tissue positions file (without a header)
    df.to_csv(f"{outdir}/{sample}/outs/spatial/tissue_positions_list.csv", header=None)
    print(f"Saved tissue positions to {outdir}/{sample}/outs/spatial/tissue_positions_list.csv")
    
    # Compute the scale factors
    y, x = img.shape[:2]
    
    # Compute the spot diameter
    if len(adata.obs) > 1:
        x_sorted = sorted(adata.obsm['spatial'][:, 0])
        if len(x_sorted) >= 2:
            spot_diameter = int((x_sorted[1] - x_sorted[0]))
        else:
            spot_diameter = 50
    else:
        spot_diameter = 50
    
    if y >= x:
        d = {
            "tissue_hires_scalef": 2000 / y,
            "tissue_lowres_scalef": 600 / y,
            "fiducial_diameter_fullres": spot_diameter + 30,
            "spot_diameter_fullres": spot_diameter
        }
    else:
        d = {
            "tissue_hires_scalef": 2000 / x,
            "tissue_lowres_scalef": 600 / x,
            "fiducial_diameter_fullres": spot_diameter + 30,
            "spot_diameter_fullres": spot_diameter
        }
    
    # Generate the scaled images
    hires_img = cv2.resize(img, (0, 0), fx=d['tissue_hires_scalef'], fy=d['tissue_hires_scalef'])
    lowres_img = cv2.resize(img, (0, 0), fx=d['tissue_lowres_scalef'], fy=d['tissue_lowres_scalef'])
    
    # Save the scale factors and images
    with open(f"{outdir}/{sample}/outs/spatial/scalefactors_json.json", "w") as out:
        json.dump(d, out, indent=2)
    
    cv2.imwrite(f"{outdir}/{sample}/outs/spatial/tissue_hires_image.png", hires_img)
    cv2.imwrite(f"{outdir}/{sample}/outs/spatial/tissue_lowres_image.png", lowres_img)
    
    print(f"Saved spatial data to {outdir}/{sample}/outs/spatial/")

def writeAdata_10Xh5(adata, output, feature_id_col="gene_ids", feature_type_col="feature_types", 
                     name_col=None, genome_col="genome", compression="gzip", compression_opts=4):
    """Write the AnnData object to a 10X-format h5 file."""
    
    # Ensure X is in CSR format and transpose it to features x barcodes
    if not isinstance(adata.X, csr_matrix):
        adata.X = csr_matrix(adata.X)
    matrix = adata.X.T  # transpose to be in the same dimensions as 10X
    
    # Keep only spots with non-zero expression (optional)
    cell_sums = adata.X.sum(axis=1).A1
    keep_cells = cell_sums > 0
    adata_subset = adata[keep_cells]
    matrix = adata_subset.X.T
    
    print(f"Keeping {adata_subset.shape[0]} spots with non-zero expression")
    
    # Barcodes must be in bytes format
    barcodes = adata_subset.obs_names.astype(str).values
    barcodes = np.array([b.encode('utf-8') for b in barcodes])
    
    feature_tags = {}
    use_feature_tag_keys = []
    
    try:
        feature_tags["id"] = adata_subset.var[feature_id_col].astype(str).values
        feature_tags["id"] = np.array([f.encode('utf-8') for f in feature_tags["id"]])
        use_feature_tag_keys.append("id")
    except KeyError:
        print(f"Error: the \"{feature_id_col}\" column does not exist in adata.var.")
        return None
    
    try:
        feature_tags["feature_type"] = adata_subset.var[feature_type_col].astype(str).values
        feature_tags["feature_type"] = np.array([ft.encode('utf-8') for ft in feature_tags["feature_type"]])
        use_feature_tag_keys.append("feature_type")
    except KeyError:
        print(f"Error: the \"{feature_type_col}\" column does not exist in adata.var.")
        return None
    
    try:
        feature_tags["genome"] = adata_subset.var[genome_col].astype(str).values
        feature_tags["genome"] = np.array([g.encode('utf-8') for g in feature_tags["genome"]])
        use_feature_tag_keys.append("genome")
    except KeyError:
        print(f"Error: the \"{genome_col}\" column does not exist in adata.var.")
        return None

    if name_col is None:
        # Use adata.var.index as the "name" dataset
        feature_tags["name"] = adata_subset.var.index.astype(str).values
        feature_tags["name"] = np.array([n.encode('utf-8') for n in feature_tags["name"]])
    else:
        try:
            feature_tags["name"] = adata_subset.var[name_col].astype(str).values
            feature_tags["name"] = np.array([n.encode('utf-8') for n in feature_tags["name"]])
        except KeyError:
            print(f"Error: the \"{name_col}\" column does not exist in adata.var.")
            return None
    use_feature_tag_keys.append("name")
    
    # Add the other columns from adata.var
    for i in adata_subset.var.columns:
        if i not in [feature_id_col, feature_type_col, name_col, genome_col]:
            feature_tags[i] = adata_subset.var[i].astype(str).values
            feature_tags[i] = np.array([v.encode('utf-8') for v in feature_tags[i]])
            use_feature_tag_keys.append(i)
    
    # Ensure the output directory exists
    os.makedirs(os.path.dirname(output), exist_ok=True)
    
    with h5py.File(output, 'w') as f:
        # Create the 'matrix' group
        matrix_gp = f.create_group("matrix")
        
        # Write the matrix components
        matrix_gp.create_dataset('data', data=matrix.data.astype(int), 
                                compression=compression, compression_opts=compression_opts)
        matrix_gp.create_dataset('indices', data=matrix.indices.astype(np.uint32), 
                                compression=compression, compression_opts=compression_opts)
        matrix_gp.create_dataset('indptr', data=matrix.indptr.astype(np.uint32), 
                                compression=compression, compression_opts=compression_opts)
        matrix_gp.create_dataset('shape', data=matrix.shape, dtype='int64')
        
        # Write the barcodes
        matrix_gp.create_dataset('barcodes', data=barcodes, 
                                compression=compression, compression_opts=compression_opts)
    
        # Write the features
        features_gp = matrix_gp.create_group('features')
        for tag_key, tag_data in feature_tags.items():
            features_gp.create_dataset(tag_key, data=tag_data, 
                                     compression=compression, compression_opts=compression_opts)
    
        # Write the list of all tag keys
        features_gp.create_dataset('_all_tag_keys', 
                                  data=np.array(use_feature_tag_keys, dtype='S'))
    
    print(f"Saved h5 file to {output}")
    return True

def main():
    # Create the output directory
    os.makedirs(args.outdir, exist_ok=True)
    
    print("=" * 50)
    print("Step 1: Reading matrix.txt")
    matrix_df = read_matrix_txt(args.matrix)
    
    print("=" * 50)
    print("Step 2: Reading alignment.json")
    coords_df = read_alignment_json(args.alignment)
    
    print("=" * 50)
    print("Step 3: Creating AnnData object")
    adata = create_adata_from_matrix_and_coords(matrix_df, coords_df)
    
    print("=" * 50)
    print("Step 4: Creating spatial data directory and updating AnnData")
    MakeSpatial(args.img, adata, args.outdir, args.sample)
    adata = update_adata_with_spatial_info(adata, args.img, args.outdir, args.sample)
    
    print("=" * 50)
    print("Step 5: Saving final AnnData object")
    # Save the final adata containing all spatial information
    adata.write_h5ad(f"{args.outdir}/{args.sample}_adata.h5ad")
    print(f"Saved final adata to {args.outdir}/{args.sample}_adata.h5ad")
    
    # Print adata information
    print("\n" + "=" * 50)
    print("Final AnnData object summary:")
    print(f"  Shape: {adata.shape}")
    print(f"  Obs columns: {adata.obs.columns.tolist()}")
    print(f"  Var columns: {adata.var.columns.tolist()}")
    print(f"  Obsm keys: {list(adata.obsm.keys())}")
    print(f"  Uns keys: {list(adata.uns.keys())}")
    
    print("=" * 50)
    print("Step 6: Creating 10X h5 file")
    h5_output = f"{args.outdir}/{args.sample}/outs/raw_feature_bc_matrix.h5"
    writeAdata_10Xh5(adata, h5_output, 
                     feature_id_col="gene_ids", 
                     feature_type_col="feature_types",
                     genome_col="genome")
    
    print("=" * 50)
    print("Done! Output saved to:", args.outdir)
    print(f"Spatial data: {args.outdir}/{args.sample}/outs/")
    print(f"Final AnnData: {args.outdir}/{args.sample}_adata.h5ad")

if __name__ == '__main__':
    main()

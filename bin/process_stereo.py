#!/usr/bin/env python3
"""
process_stereo.py
====================================
Processes post processed stereo output
"""

from __future__ import annotations

import csv
import os
import fire

import scanpy as sc
import numpy as np
import pandas as pd
import tifffile
from process_h5ad import h5ad_to_zarr


def stereo_to_anndata(path: str, filter_prefix: str = "Blank-") -> sc.AnnData:
    """Function to create an AnnData object from a MERSCOPE output directory.

    Args:
        path (str): Path to a MERSCOPE output directory
        filter_prefix (str, optional): Prefix to filter out of the data. Defaults to `Blank-`

    Returns:
        AnnData: AnnData object created from the MERSCOPE output data
    """

    m = pd.read_csv(os.path.join(path, "expression_matrix.csv"), index_col=0)
    if filter_prefix and len(filter_prefix):
        m = m.loc[:, ~m.columns.str.startswith(filter_prefix)]
    m.index = m.index.astype(str)

    cells = pd.read_csv(os.path.join(path, "points.csv"), index_col=0)
    cells.index = cells.index.astype(str)

    adata = sc.AnnData(
        m.to_numpy(),
        dtype=np.float32,
        obs=cells.loc[m.index],
        var=m.columns.to_frame(name="gene"),
    )

    adata.obs["total_counts"] = adata.X.sum(axis=1)
    adata.obs["n_genes_by_counts"] = (adata.X > 0).sum(axis=1)

    adata.var["total_counts"] = adata.X.sum(axis=0)
    adata.var["n_cells_by_counts"] = (adata.X > 0).sum(axis=0)

    sp_coords = adata.obs[["center_x", "center_y"]].values

    adata.obsm["spatial"] = sp_coords

    return adata


def stereo_to_zarr(
        path: str,
        stem: str,
        filter_prefix: str = "Blank-",
        save_h5ad: bool = False,
        **kwargs,
) -> str:
    """Function to write to Zarr an AnnData object created from  output data

    Args:
        path (str): Path to a MERSCOPE output directory
        stem (str): Prefix for the output Zarr filename
        filter_prefix (str, optional): Prefix to filter out of the data. Defaults to `Blank-`
        save_h5ad (bool, optional): If the AnnData object should also be written to an h5ad file. Defaults to False.

    Returns:
        str: Output Zarr filename
    """

    adata = stereo_to_anndata(path, filter_prefix)
    if save_h5ad:
        adata.write_h5ad(f"tmp-{stem}.h5ad")
    zarr_file = h5ad_to_zarr(adata=adata, stem=stem, **kwargs)

    return zarr_file


def load_points(csv_path):
    points = []
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            point_id = int(row['EntityID'])
            x = int(row['center_x'])
            y = int(row['center_y'])
            points.append((point_id, x, y))
    return points


def create_label_image(points, output_path="points_label.tiff", dot_size=1, shape='square', x_offset=0, y_offset=0):
    if not points:
        raise ValueError("No points provided.")

    shape = shape.lower()
    if shape not in ['square', 'circle']:
        raise ValueError("Shape must be either 'square' or 'circle'.")


    # Determine bounds (before offset)
    xs = [x for _, x, _ in points]
    ys = [y for _, _, y in points]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)

    # Add margin to accommodate dot size
    radius = dot_size // 2
    # width = max_x - min_x + 1 + dot_size
    # height = max_y - min_y + 1 + dot_size
    width = max_x + 1 + dot_size
    height = max_y + 1 + dot_size

    print(f"Image size: {width} x {height}")
    print(f"Dot size: {dot_size}, Shape: {shape}")
    print(f"Applying offsets: x_offset={x_offset}, y_offset={y_offset}")

    # Create empty image (background = 0)
    image_array = np.zeros((height, width), dtype=np.uint32)

    print(f"jfjkldkfjelkjf: {image_array[15000, 15500]}")
    
    for point_id, x, y in points:
        # x_adj = x + x_offset - min_x + radius
        # y_adj = y + y_offset - min_y + radius
        x_adj = x + x_offset + radius
        y_adj = y + y_offset + radius

        if point_id == 174:
            print(f"x = {x}, y = {y}, min_x = {min_x}, min_y = {min_y}, x_adj = {x_adj}, y_adj = {y_adj}")

        for dx in range(-radius, radius + 1):
            for dy in range(-radius, radius + 1):
                px = x_adj + dx
                py = y_adj + dy
                if 0 <= px < width and 0 <= py < height:
                    if shape == 'circle':
                        if dx ** 2 + dy ** 2 <= radius ** 2:
                            image_array[py, px] = point_id
                    else:  # square
                        image_array[py, px] = point_id

    print(f"jfjkldkfjelkjf: {image_array[15000, 15500]}")

    tifffile.imwrite(output_path, image_array)
    print(f"Saved label TIFF to {output_path}")


def stereo_label(
        stem: str, path: str, shape: tuple[int, int], z_index: list[int] = [0]
) -> None:
    """Writes a label image tif file with drawn labels according
    to `points.csv` data stored in stereo post process output directory

    Args:
        stem (str): Prefix for the output image filename.
        path (str): Path to the stereo post processed output directory
        shape (tuple[int, int]): Output image shape.
        z_index (list[int], optional): Z indices to process. Defaults to [0].
    """

    pts = load_points(os.path.join(path, "points.csv"))
    create_label_image(
        pts,
        output_path=f"{stem}-label.tif",
        # dot_size=380,
        dot_size=80,
        # dot_size=8,
        shape="square",
        x_offset=0,
        y_offset=0
    )

    return


if __name__ == "__main__":
    fire.Fire(stereo_to_zarr)

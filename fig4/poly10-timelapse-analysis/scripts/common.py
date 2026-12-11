"""Shared helpers for the Poly10 time-lapse pipeline.

Conventions (used by every script):
  dataset   : "GFP" | "RFP"
  well      : e.g. "B1" (row letter + column number, no zero padding)
  field     : int, 1-based Harmony FieldID
  timepoint : int, 0-based Harmony TimepointID   (file name uses sk = timepoint + 1)
  label     : int, cellpose mask label within one (dataset, well, field, timepoint) image
  cell_id   : "{dataset}_{well}_f{field}_t{timepoint:03d}_c{label}"
Raw data under cfg['input_root'] is strictly read-only.
"""
import os
import sys
import logging

os.environ.setdefault("OPENCV_LOG_LEVEL", "ERROR")  # silence Harmony private TIFF tag warnings

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR_DEFAULT = os.path.dirname(HERE)
DEFAULT_CFG = os.path.join(OUTPUT_DIR_DEFAULT, "config", "config.yaml")
ROW_LETTERS = "ABCDEFGHIJKLMNOP"


def load_config(path=None):
    with open(path or os.environ.get("POLY10_CONFIG", DEFAULT_CFG)) as f:
        cfg = yaml.safe_load(f)
    return cfg


def out_path(cfg, *parts, mkdir=True):
    p = os.path.join(cfg["output_dir"], *parts)
    if mkdir:
        d = p if os.path.splitext(p)[1] == "" else os.path.dirname(p)
        os.makedirs(d, exist_ok=True)
    return p


def dataset_image_dir(cfg, dataset):
    return os.path.join(cfg["input_root"], cfg["datasets"][dataset]["dir"], "Images")


def well_name(row, col):
    return f"{ROW_LETTERS[int(row) - 1]}{int(col)}"


def parse_well(well):
    return ROW_LETTERS.index(well[0]) + 1, int(well[1:])


def raw_image_path(cfg, dataset, well, field, channel_id, timepoint):
    row, col = parse_well(well)
    fn = f"r{row:02d}c{col:02d}f{int(field):02d}p01-ch{int(channel_id)}sk{int(timepoint) + 1}fk1fl1.tiff"
    return os.path.join(dataset_image_dir(cfg, dataset), fn)


def channel_id(cfg, dataset, role):
    return int(cfg["datasets"][dataset]["channels"][role])


def read_raw(path):
    """Read a Harmony 16-bit LZW TIFF (read-only). cv2 is used because the base
    env's tifffile lacks imagecodecs for LZW; both give identical arrays."""
    import cv2
    im = cv2.imread(path, cv2.IMREAD_UNCHANGED)
    if im is None:
        raise FileNotFoundError(path)
    return im


def read_channel(cfg, dataset, well, field, role, timepoint):
    return read_raw(raw_image_path(cfg, dataset, well, field, channel_id(cfg, dataset, role), timepoint))


def mask_path(cfg, dataset, well, field, timepoint, mkdir=False):
    p = os.path.join(cfg["output_dir"], "02_segmentation", "masks", dataset, well,
                     f"f{int(field):02d}", f"t{int(timepoint):03d}.tif")
    if mkdir:
        os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def read_mask(cfg, dataset, well, field, timepoint):
    import tifffile
    return tifffile.imread(mask_path(cfg, dataset, well, field, timepoint))


def load_samples(cfg):
    """Poly10_Video.csv -> DataFrame[dataset, well, sample, row, col, sample_role].
    Only information present in the CSV is used; sample_role is a direct lookup
    of the CSV 'Sample' string against cfg['sample_roles']."""
    import pandas as pd
    df = pd.read_csv(cfg["sample_csv"], encoding="utf-8-sig", keep_default_na=False)  # "None" is a sample name, not NA
    df = df.rename(columns={"Well": "well", "No": "dataset", "Sample": "sample",
                            "Row": "row", "Column": "col"})
    roles = {v: k for k, v in cfg["sample_roles"].items()}
    df["sample_role"] = df["sample"].map(roles).fillna("polyX")
    df["sample"] = df["sample"].astype(str)
    return df[["dataset", "well", "sample", "row", "col", "sample_role"]]


def load_image_index(cfg, dataset):
    import pandas as pd
    return pd.read_parquet(out_path(cfg, "00_inventory", f"image_index_{dataset}.parquet", mkdir=False))


def load_frame_times(cfg, dataset):
    """Per (well, field, timepoint) acquisition time in minutes since the first
    image of the dataset (from per-image AbsTime [metadata]).  Read from CSV so
    that both conda envs (different pyarrow versions) can use it."""
    import pandas as pd
    df = pd.read_csv(out_path(cfg, "00_inventory", f"frame_times_{dataset}.csv", mkdir=False))
    df["abs_time"] = pd.to_datetime(df["abs_time"], utc=True, errors="coerce")
    df["frame_usable"] = df["frame_usable"].astype(bool)
    return df


def get_logger(name, cfg=None, logfile=None):
    lg = logging.getLogger(name)
    if lg.handlers:
        return lg
    lg.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s [%(name)s] %(levelname)s %(message)s")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    lg.addHandler(sh)
    if cfg is not None:
        logfile = logfile or out_path(cfg, "logs", f"{name}.log")
    if logfile:
        fh = logging.FileHandler(logfile)
        fh.setFormatter(fmt)
        lg.addHandler(fh)
    return lg

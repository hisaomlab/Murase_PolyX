"""Folders shared by all scripts.

RAW   folder with the FV3000 movies (*_LSM.oir). Set the environment variable FRAP_RAW_DIR, or put the
      movies in raw_data/ next to frap/.
ROOT  results folder: FRAP_analysis/ next to frap/. If frap/ is placed inside a folder named FRAP_analysis,
      results go to that folder and the movies are looked for in its parent.
"""
import os, sys, glob

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.basename(BASE) == 'FRAP_analysis':
    ROOT, _raw = BASE, os.path.dirname(BASE)
else:
    ROOT, _raw = os.path.join(BASE, 'FRAP_analysis'), os.path.join(BASE, 'raw_data')
RAW = os.environ.get('FRAP_RAW_DIR', _raw)


def raw_movies():
    files = sorted(glob.glob(os.path.join(RAW, '*_LSM.oir')))
    if not files:
        sys.exit(f'No *_LSM.oir movies found in {RAW}\n'
                 'Set FRAP_RAW_DIR to the folder that holds them, or put them in raw_data/ (see README, "From the raw movies").')
    return files

"""Compatibility launcher for the new CATS_3D_Spherical package."""
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).resolve().parents[3] / 'CATS_3D_Spherical/fit/run.py'), run_name='__main__')

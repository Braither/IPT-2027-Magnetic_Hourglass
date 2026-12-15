"""Import the previous solver and crossing analysis without modifying their files."""
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
UNIFORM=HERE.parent/"uniform_constant_overnight"
sys.path.insert(0,str(UNIFORM))
import launch as base
from launch import ROOT, DT, OPENING, D, OBS, campaign, c01, csv_out, utc

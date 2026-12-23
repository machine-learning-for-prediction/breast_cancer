import sys
import subprocess
import importlib.util

if sys.version_info < (3, 9):
    raise RuntimeError("Python 3.9 or newer is required.")

PACKAGES = {
    "numpy": "numpy",
    "pandas": "pandas",
    "scipy": "scipy",
    "statsmodels": "statsmodels",
    "lifelines": "lifelines",
    "requests": "requests",
    "matplotlib": "matplotlib",
}

missing_packages = [
    package
    for module, package in PACKAGES.items()
    if importlib.util.find_spec(module) is None
]

if missing_packages:
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", *missing_packages]
    )

import os
import re
import json
import time
import tarfile
import hashlib
import shutil
import warnings
import platform

from pathlib import Path
from datetime import datetime, timezone
from importlib.metadata import version

import numpy as np
import pandas as pd
import requests

from scipy.stats import spearmanr, mannwhitneyu, rankdata
from statsmodels.stats.multitest import multipletests
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from lifelines.exceptions import ConvergenceWarning

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
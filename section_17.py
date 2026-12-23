import os, shutil
from pathlib import Path
from google.colab import files

run_dir = Path(os.environ["RUN"]) if os.getenv("RUN") else sorted(Path(".").glob("Breast_cancer_*"))[-1]
zip_path = shutil.make_archive("/content/results", "zip", run_dir, "results")
files.download(zip_path)
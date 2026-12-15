from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
scripts=root/'scripts'
stages=['01_audit_and_eda.py','02_frozen_results.py']
if '--frozen-only' not in sys.argv:
    stages+=['03_fit_sensitivities.py','04_summarize_sensitivities.py','05_render_figures.py']
(root/'results').mkdir(exist_ok=True)
for name in stages:
    subprocess.run([sys.executable,str(scripts/name)],check=True)

"""Run the whole pipeline in order."""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for s in ["01_fetch_inputs.py", "02_ctd_sildenafil.py", "03_string_network.py", "04_reactome_ora.py",
          "05_figure_S1.py", "06_environment.py", "07_verify_against_manuscript.py"]:
    print("=" * 20, s, flush=True)
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, s)], cwd=HERE)
    if r.returncode: sys.exit("%s failed" % s)

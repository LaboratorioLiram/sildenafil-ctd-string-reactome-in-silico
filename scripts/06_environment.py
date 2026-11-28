"""Record the software environment and run settings (outputs/environment.txt)."""
import os, sys, platform, importlib, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
lines = ["Python %s" % sys.version.replace("\n", " "), "Platform %s" % platform.platform(), ""]
for mod in ["pandas", "numpy", "scipy", "networkx", "matplotlib", "sklearn", "requests", "openpyxl"]:
    lines.append("%-12s %s" % (mod, importlib.import_module(mod).__version__))
lines += ["", "Settings", "  STRING: Homo sapiens (9606), functional network, required score 0.700, no additional interactors",
          "  Louvain: networkx louvain_communities, weight = STRING combined score, seed = 42",
          "  Reactome: release 97 (ReactomePathways.gmt), pathways of 5-500 genes, one-sided hypergeometric test",
          "  FDR: Benjamini-Hochberg over pathways with >= 1 input gene; significant = FDR < 0.05 and >= 3 genes",
          "  Clustering: scikit-learn AgglomerativeClustering, average linkage, precomputed 1 - Jaccard, cut at distance <= 0.5",
          "  Random seeds: Louvain 42; figure layout spring_layout seed 3 (layout only)", ""]
mf = os.path.join(OUT, "input_manifest.tsv")
if os.path.exists(mf): lines += ["Input files (outputs/input_manifest.tsv)", open(mf, encoding="utf-8").read()]
sj = os.path.join(OUT, "string_version.json")
if os.path.exists(sj): lines += ["STRING version: " + json.dumps(json.load(open(sj)))]
open(os.path.join(OUT, "environment.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines[:14]))

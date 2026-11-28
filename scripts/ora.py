"""Over-representation analysis against Reactome and pathway clustering (library used by 04_reactome_ora.py)."""
import os, collections
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from sklearn.cluster import AgglomerativeClustering
from common import RAW

MIN_SIZE, MAX_SIZE, MIN_OVERLAP, FDR_CUTOFF, JACCARD_DISTANCE = 5, 500, 3, 0.05, 0.5

def load_reactome():
    """Reactome release 97 gene sets (gene symbols), from ReactomePathways.gmt.
    Returns (pathway ID -> set of symbols, pathway ID -> name)."""
    sets, names = {}, {}
    with open(os.path.join(RAW, "ReactomePathways.gmt"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names[f[1]] = f[0]; sets[f[1]] = set(f[2:])
    return sets, names

def bh(p):
    p = np.asarray(p, float); n = len(p); order = np.argsort(p)
    q = np.empty(n); prev = 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        prev = min(prev, p[i] * n / rank); q[i] = prev
    return q

def ora(input_ids, pathway_sets, names, background=None, min_overlap=MIN_OVERLAP, family="overlap1"):
    """One-sided hypergeometric test per pathway. Pathways of 5-500 genes (counted inside the background).
    family='overlap1': Benjamini-Hochberg over pathways with at least one input gene; 'all': over all pathways in the size window."""
    bg = set().union(*pathway_sets.values()) if background is None else set(background)
    inp = set(input_ids) & bg
    N, n = len(bg), len(inp); rows = []
    for p, s in pathway_sets.items():
        s = s & bg; K = len(s)
        if not (MIN_SIZE <= K <= MAX_SIZE): continue
        ov = inp & s; k = len(ov)
        if family == "overlap1" and k == 0: continue
        pv = hypergeom.sf(k - 1, N, K, n) if k > 0 else 1.0
        rows.append((p, names[p], K, k, pv, sorted(ov)))
    d = pd.DataFrame(rows, columns=["pathway", "name", "pathway_size", "overlap", "p", "genes"])
    if d.empty: return d.assign(fdr=[]), N, n
    d["fdr"] = bh(d.p.values)
    d["fdr"] = d.fdr.round(12)
    d = d.sort_values(["fdr", "p", "name"]).reset_index(drop=True)
    d["significant"] = (d.fdr < FDR_CUTOFF) & (d.overlap >= min_overlap)
    return d, N, n

def cluster(sig):
    """Average-linkage agglomerative clustering on 1 - Jaccard of the overlapping input genes; cut at distance <= 0.5."""
    if len(sig) == 0: return sig.assign(cluster=[])
    sig = sig.reset_index(drop=True)
    if len(sig) == 1: sig["cluster"] = 1; return sig
    sets = [set(g) for g in sig.genes]
    D = np.zeros((len(sets), len(sets)))
    for i in range(len(sets)):
        for j in range(len(sets)):
            D[i, j] = 1 - len(sets[i] & sets[j]) / len(sets[i] | sets[j])
    lab = AgglomerativeClustering(n_clusters=None, metric="precomputed", linkage="average",
                                  distance_threshold=JACCARD_DISTANCE + 1e-9).fit_predict(D)   # +1e-9: cut at distance <= 0.5
    sig = sig.copy(); sig["cluster"] = lab
    # representative = lowest FDR (ties: lowest Reactome ID number); clusters ordered by the representative's FDR, then name
    sig["_id"] = sig.pathway.str.extract(r"(\d+)$")[0].astype(int)
    sig = sig.sort_values(["fdr", "_id"]).reset_index(drop=True)
    reps = sig.groupby("cluster").head(1).sort_values(["fdr", "name"])
    sig["cluster"] = sig.cluster.map({c: i + 1 for i, c in enumerate(reps.cluster)})
    return sig.sort_values(["cluster", "fdr", "_id"]).drop(columns="_id").reset_index(drop=True)

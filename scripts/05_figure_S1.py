"""Supplementary Figure S1: STRING network of the 35 genes, drawn from the saved STRING output
(outputs/string_edges.tsv) and the Louvain communities (outputs/node_table.csv, seed 42).

Figure size equals the size in the manuscript file (5.91 x 4.68 in), so font sizes in points are the printed sizes:
node labels 7.2 pt, legend 8.5 pt, note 8 pt. Node positions come from a spring layout followed by an
overlap-removal step; they are not part of the data (only edges, weights and communities are).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, networkx as nx, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from common import *

edges = pd.read_csv(os.path.join(OUT, "string_edges.tsv"), sep="\t")
nodes = pd.read_csv(os.path.join(OUT, "node_table.csv"), dtype={"community": str})
G = nx.Graph(); G.add_nodes_from(nodes.gene)
for e in edges.itertuples():
    G.add_edge(e.preferredName_A, e.preferredName_B, weight=float(e.score))
comm = {r.gene: r.community for r in nodes.itertuples()}
iso = [n for n in G if comm[n] == "isolated"]
ncomm = sorted({int(c) for c in comm.values() if c != "isolated"})
size = {c: sum(1 for v in comm.values() if v == str(c)) for c in ncomm}
PAL = {1: "#0072B2", 2: "#E69F00", 3: "#009E73", 4: "#CC79A7", 5: "#56B4E9"}
DARK = {"#0072B2", "#009E73"}
col = {n: PAL[int(comm[n])] for n in G if n not in iso}
col.update({iso[0]: "#D55E00", iso[1]: "#F0E442"} if len(iso) == 2 else {})

W, H = 5.91, 4.68
fig = plt.figure(figsize=(W, H), dpi=450); fig.patch.set_facecolor("#FCFCFB")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, W); ax.set_ylim(0, H)
deg = dict(G.degree())
R = {n: max(0.19 + 0.0028 * deg[n], 0.225 if len(n) >= 6 else 0) for n in G}
comps = sorted(nx.connected_components(G.subgraph([n for n in G if n not in iso])), key=len, reverse=True)
main, small = comps[0], comps[1:]
Hm = G.subgraph(main)
p0 = nx.spring_layout(Hm, pos=nx.kamada_kawai_layout(Hm, weight=None), weight="weight", k=1.9 / np.sqrt(len(Hm)), iterations=400, seed=3)
xs = np.array([p[0] for p in p0.values()]); ys = np.array([p[1] for p in p0.values()])
x0, x1, y0, y1 = 0.3, 4.6, 1.0, 3.9
P = {n: np.array([x0 + (p[0] - xs.min()) / (xs.max() - xs.min()) * (x1 - x0), y0 + (p[1] - ys.min()) / (ys.max() - ys.min()) * (y1 - y0)]) for n, p in p0.items()}
nl = list(P)
for it in range(4000):                           # remove overlaps, keep connected genes close
    F = {n: np.zeros(2) for n in nl}
    for a in range(len(nl)):
        for b in range(a + 1, len(nl)):
            u, v = nl[a], nl[b]; d = P[u] - P[v]; L = np.linalg.norm(d) + 1e-9; mn = R[u] + R[v] + 0.035
            if L < mn: f = (mn - L) * 0.5 * d / L; F[u] += f; F[v] -= f
    for u, v, dd in Hm.edges(data=True):
        d = P[v] - P[u]; L = np.linalg.norm(d) + 1e-9; tgt = R[u] + R[v] + 0.35
        if L > tgt: f = (0.006 if it < 2000 else 0.0) * (L - tgt) * d / L * (0.5 + dd["weight"]); F[u] += f; F[v] -= f
    for n in nl:
        P[n] = P[n] + F[n]
        P[n][0] = min(max(P[n][0], R[n] + 0.05), 4.75 - R[n]); P[n][1] = min(max(P[n][1], 1.0 + R[n]), H - 0.62 - R[n])
for k, c in enumerate(small):                    # small components (the FSHB-LHB pair) to the right
    a, b = sorted(c); P[a] = np.array([5.30, 3.05 - 1.4 * k]); P[b] = np.array([5.30, 2.35 - 1.4 * k])
for k, n in enumerate(iso):
    P[n] = np.array([1.85 + 1.7 * k, 0.30])
for u, v, d in G.edges(data=True):
    ax.plot([P[u][0], P[v][0]], [P[u][1], P[v][1]], color="#8FB4E8", alpha=0.55, lw=0.4 + 2.6 * (d["weight"] - 0.7) / 0.3, solid_capstyle="round", zorder=1)
for n in G:
    ax.add_patch(Circle(P[n], R[n], fc=col[n], ec="black", lw=0.5, zorder=3))
    ax.text(P[n][0], P[n][1], n, ha="center", va="center", fontsize=7.2, style="italic", color="white" if col[n] in DARK else "black", zorder=4)
ax.text(2.7, 0.68, "genes without STRING edges at this confidence", ha="center", va="center", fontsize=8, color="#444444")
for i, c in enumerate(ncomm):
    x, y = [(0.12, 4.45), (2.05, 4.45), (3.98, 4.45), (0.12, 4.17), (2.05, 4.17)][i]
    ax.plot([x], [y], marker="o", ms=6, mfc=PAL[c], mec="black", mew=0.5, ls="none")
    ax.text(x + 0.13, y, "community %d (n = %d)" % (c, size[c]), fontsize=8.5, va="center", ha="left")
fig.savefig(os.path.join(OUT, "Figure_S1_STRING_network.png"), dpi=450, facecolor=fig.get_facecolor())
fig.savefig(os.path.join(OUT, "Figure_S1_STRING_network.pdf"), facecolor=fig.get_facecolor())
bad = [(u, v) for a_, u in enumerate(nl) for v in nl[a_ + 1:] if np.linalg.norm(P[u] - P[v]) < R[u] + R[v] - 0.01]
print("overlapping nodes:", bad or "none")

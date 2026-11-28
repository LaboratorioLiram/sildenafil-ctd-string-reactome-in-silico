"""Supplementary Figure S1: STRING network of the 35 genes, drawn from the saved STRING output
(outputs/string_edges.tsv) and the Louvain communities (outputs/node_table.csv, seed 42).

Figure size equals the size in the manuscript file (5.91 x 4.68 in), so font sizes in points are the printed sizes:
node labels 7 pt, title 6.6 pt, legend 6.2 pt, note 7 pt. Edges, edge widths and communities come from the data. Node
positions are not part of the data: they start from the arrangement of the earlier version of the figure (ORIG below, in
pixels of a 1600 x 1266 rendering of that figure) and are then moved apart only as far as needed to avoid overlaps with
the larger labels.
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

ORIG = {"FASN": (432, 303), "FABP4": (496, 286), "ADIPOQ": (565, 283), "GPT": (664, 297), "CEBPB": (473, 355), "CEBPA": (549, 352),
        "SLC2A4": (621, 346), "PPARG": (510, 418), "INS": (590, 418), "LDHA": (627, 481), "HIF1A": (511, 525), "TP53": (586, 534),
        "TNF": (722, 515), "IL4": (805, 513), "IL5": (866, 487), "IL4R": (945, 524), "ARG1": (821, 580), "NOS3": (761, 609),
        "NOS2": (880, 608), "CREB1": (455, 568), "CASP3": (637, 582), "TGFB1": (533, 617), "BCL2": (606, 645), "AGT": (425, 659),
        "PRKG1": (147, 699), "TRPC6": (237, 717), "FN1": (572, 708), "CCN2": (477, 730), "COL1A1": (532, 761), "SOD1": (635, 829),
        "CAT": (666, 962), "FSHB": (1293, 258), "LHB": (1453, 258), "DES": (448, 1138), "TUBA1A": (958, 1138)}
W, H = 5.91, 4.68
fig = plt.figure(figsize=(W, H), dpi=450); fig.patch.set_facecolor("#FCFCFB")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, W); ax.set_ylim(0, H)
deg = dict(G.degree())
R = {n: max(0.115 + 0.0048 * deg[n], 0.03 * len(n) + 0.035) for n in G}
for n in iso: R[n] = 0.2                              # the two genes without edges are drawn the same size
def px(n): return np.array([ORIG[n][0] / 1600 * W, H - ORIG[n][1] / 1266 * H])
P = {n: px(n) for n in G}
fixed = set(iso) | {"FSHB", "LHB"}
nl = [n for n in G if n not in fixed]
c0 = np.mean([P[n] for n in nl if n not in ("PRKG1", "TRPC6", "CAT", "SOD1")], axis=0)
for n in nl:                                         # open the arrangement up around its centre, then remove overlaps
    P[n] = c0 + (P[n] - c0) * 1.35
XL, XR, YB, YT = 0.08, W - 0.08, 0.98, H - 0.62
for n in nl:
    P[n][0] = min(max(P[n][0], XL + R[n]), XR - R[n]); P[n][1] = min(max(P[n][1], YB + R[n]), YT - R[n])
for it in range(6000):
    F = {n: np.zeros(2) for n in nl}
    for a in range(len(nl)):
        for b in range(a + 1, len(nl)):
            u, v = nl[a], nl[b]; d = P[u] - P[v]; L = np.linalg.norm(d) + 1e-9; mn = R[u] + R[v] + 0.03
            if L < mn: f = (mn - L) * 0.5 * d / L; F[u] += f; F[v] -= f
    for n in nl:
        P[n] = P[n] + F[n]
        P[n][0] = min(max(P[n][0], XL + R[n]), XR - R[n]); P[n][1] = min(max(P[n][1], YB + R[n]), YT - R[n])
for u, v, d in G.edges(data=True):
    ax.plot([P[u][0], P[v][0]], [P[u][1], P[v][1]], color="#8FB4E8", alpha=0.6, lw=0.4 + 2.6 * (d["weight"] - 0.7) / 0.3, solid_capstyle="round", zorder=1)
for n in G:
    ax.add_patch(Circle(P[n], R[n], fc=col[n], ec="black", lw=0.5, zorder=3))
    ax.text(P[n][0], P[n][1], n, ha="center", va="center", fontsize=7, style="italic", color="white" if col[n] in DARK else "black", zorder=4)
ax.text(W / 2, H - 0.17, "STRING functional network (edge width = confidence; node size = degree; colour = Louvain community)",
        ha="center", va="center", fontsize=6.6, color="#222222")
ax.text(2.7, 0.78, "genes without STRING edges at this confidence", ha="center", va="center", fontsize=7, color="#555555")
for i, c in enumerate(ncomm):
    x, y = 0.10 + 1.17 * i, H - 0.40
    ax.plot([x], [y], marker="o", ms=5.5, mfc=PAL[c], mec="black", mew=0.5, ls="none")
    ax.text(x + 0.12, y, "community %d (n = %d)" % (c, size[c]), fontsize=6.2, va="center", ha="left", color="#333333")
fig.savefig(os.path.join(OUT, "Figure_S1_STRING_network.png"), dpi=450, facecolor=fig.get_facecolor())
fig.savefig(os.path.join(OUT, "Figure_S1_STRING_network.pdf"), facecolor=fig.get_facecolor())
allp = list(G)
bad = [(u, v) for a_, u in enumerate(allp) for v in allp[a_ + 1:] if np.linalg.norm(P[u] - P[v]) < R[u] + R[v] - 0.01]
print("overlapping nodes:", bad or "none")

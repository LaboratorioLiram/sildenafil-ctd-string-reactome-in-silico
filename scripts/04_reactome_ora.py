"""Reactome over-representation analysis, clustering, sensitivity analyses and leave-one-study-out.

Methods (as in the manuscript)
  * Reactome release 97 (ReactomePathways.gmt); pathways with 5-500 genes; background = all Reactome-annotated
    genes (11,990).
  * One-sided hypergeometric test per pathway; Benjamini-Hochberg FDR over the tested pathways (pathways with at
    least one input gene); significant = FDR < 0.05 and >= 3 overlapping genes.
  * Pathways grouped by average-linkage agglomerative clustering on 1 - Jaccard of the overlapping input genes,
    cut at distance <= 0.5; the pathway with the lowest FDR represents each cluster (ties: alphabetical).
  * Primary input: the 35 genes with at least one sildenafil interaction in Mus musculus.
  * Leave-one-study-out (LOSO): each article that is the only Mus musculus source of at least one gene is removed in
    turn, together with those genes; a cluster is robust when at least one of its pathways stays significant.
  * Sensitivity analyses: (1) all organisms (77 genes); (2) genes with >= 2 interaction records; (3) genes with
    >= 1 direct (activity, binding or post-translational) record; (4) background restricted to genes with at least
    one CTD record in Mus musculus (any chemical).

Operational definitions that the Methods leave open (stated here so that they can be checked):
  * ">= 2 interaction records" counts the CTD records for sildenafil citrate in any organism, among the 77 mapped genes.
  * "Direct record" is applied to the 35 primary (Mus musculus) genes and to their Mus musculus records only: a gene
    qualifies when at least one of its mouse records has an action other than 'expression' (activity, binding, cleavage,
    phosphorylation, localization, import and 'reaction'). The Methods describe it as "activity, binding or
    post-translational"; the strict reading of that wording (17 genes, all organisms) gives 4 clusters, whereas the
    definition above (23 genes) reproduces the 7 clusters and every row of the Table 5 sensitivity column reported
    in the manuscript. Note that 'reaction' records are mostly records of sildenafil modifying the effect of another
    chemical (for example "sildenafil inhibits the reaction [doxorubicin results in increased activity of CASP3]"), so
    "direct" here means "not limited to an expression change", not "direct physical interaction".
  * Restricted background = Reactome-annotated genes whose human Gene ID has a Mus musculus record in the CTD
    chemical-gene interaction file.
  * A primary cluster counts as "significant" in a variant/LOSO analysis when at least one of its pathways is.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from common import *
from ora import *

sets, names = load_reactome()
REACTOME_BG = set().union(*sets.values())

m = pd.read_csv(os.path.join(OUT, "gene_mapping_table.csv"), dtype=str).fillna("")
mapped = m[m.mapped == "Yes"]
PRIMARY = sorted(m[m.in_primary_set == "Yes"].human_symbol.unique())
ALL77 = sorted(mapped.human_symbol.unique())
recs = pd.read_csv(os.path.join(OUT, "sildenafil_ctd_records.csv"), dtype=str)
gi = read_human_gene_info(); id2sym = dict(zip(gi.GeneID, gi.Symbol))
recs["human"] = recs.GeneID.map(id2sym).fillna(recs.GeneSymbol.str.upper().map(RODENT_TO_HUMAN))

def save(df, name):
    df.assign(genes=df.genes.map(lambda g: " ".join(g)) if len(df) else []).to_csv(os.path.join(OUT, name), index=False)

def run(genes, background=None, tag=None):
    d, N, n = ora(genes, sets, names, background=background)
    sig = d[d.significant]
    if tag:
        save(d, "ora_%s_all_tested.csv" % tag)
        save(cluster(sig) if len(sig) else sig.assign(cluster=[]), "ora_%s_significant_clustered.csv" % tag)
    return d, sig, N, n

# ------------------------------------------------------------------ primary analysis
d0, sig0, N0, n0 = run(PRIMARY, tag="primary")
base = cluster(sig0)
nclust = base.cluster.nunique()
print("primary: background %d, input %d, tested %d, significant %d, clusters %d" % (N0, n0, len(d0), len(sig0), nclust))
cl_paths = {k: set(g.pathway) for k, g in base.groupby("cluster")}

def recovered(sig):
    sp = set(sig.pathway)
    return {k: bool(ps & sp) for k, ps in cl_paths.items()}

# ------------------------------------------------------------------ sensitivity analyses
def not_expression_only(a):
    """True when the record's actions include a term other than 'expression' (activity, binding, cleavage, phosphorylation,
    reaction, localization, import, ...), i.e. the record is not limited to a change in expression."""
    return isinstance(a, str) and bool({x.split("^")[-1] for x in a.split("|")} - {"expression"})
recs["direct"] = (recs.Organism == MOUSE) & recs.InteractionActions.map(not_expression_only)
cnt = recs.groupby("human").size()
ids_mouse_any = set(read_ctd_ixns().query("Organism == @MOUSE").GeneID.map(id2sym).dropna())
BG_MOUSE = REACTOME_BG & ids_mouse_any
pd.Series(sorted(REACTOME_BG)).to_csv(os.path.join(OUT, "background_reactome_annotated_genes.txt"), index=False, header=False)
pd.Series(sorted(BG_MOUSE)).to_csv(os.path.join(OUT, "background_restricted_mouse_ctd_genes.txt"), index=False, header=False)

variants = {
    "all_organisms": (ALL77, None),
    "records_ge2": ([g for g in ALL77 if cnt.get(g, 0) >= 2], None),
    "direct_record": ([g for g in PRIMARY if g in set(recs[recs.direct].human.dropna())], None),
    "mouse_ctd_background": (PRIMARY, BG_MOUSE),
}
sens, sens_summary = {}, {}
for tag, (genes, bg) in variants.items():
    d, sig, N, n = run(genes, bg, tag="sens_" + tag)
    cc = cluster(sig) if len(sig) else sig
    rec = recovered(sig)
    sens[tag] = rec
    sens_summary[tag] = dict(input_genes=len(genes), input_in_background=n, background=N, pathways=len(sig),
                             clusters=int(cc.cluster.nunique()) if len(cc) else 0, primary_clusters_recovered=int(sum(rec.values())))
    print(tag, sens_summary[tag])

# ------------------------------------------------------------------ check: effect of the two excluded identifiers
# GLUT1 (CTD Gene ID 38109, one Mus musculus record) is assigned to SLC2A1 and PDE5 (Gene ID 582146) to PDE5A, which is
# the resolution that the main analysis does not make; the primary analysis is repeated with both added.
d, sig, N, n = run(sorted(set(PRIMARY) | {"SLC2A1", "PDE5A"}), tag="check_glut1_pde5_mapped")
rec = recovered(sig)
mapping_check = dict(input_genes=len(PRIMARY) + 2, input_in_background=n, pathways=len(sig),
                     clusters=int(cluster(sig).cluster.nunique()), primary_clusters_recovered=int(sum(rec.values())),
                     pathways_not_in_primary=len(set(sig.pathway) - set(base.pathway)))
print("check_glut1_pde5_mapped", mapping_check)

# ------------------------------------------------------------------ leave-one-study-out
mouse_p = {r.human_symbol: set(p for p in r.pmids_mouse.replace(" ", "").split("|") if p) for r in m[m.in_primary_set == "Yes"].itertuples()}
sole = {}
for g, ps in mouse_p.items():
    if len(ps) == 1:
        sole.setdefault(next(iter(ps)), []).append(g)
loso_rows, loso_rec = [], {}
for pmid, genes_removed in sorted(sole.items()):
    keep = [g for g in PRIMARY if g not in genes_removed]
    d, sig, N, n = run(keep)
    rec = recovered(sig); loso_rec[pmid] = rec
    loso_rows.append(dict(pmid_removed=pmid, genes_removed=" ".join(sorted(genes_removed)), genes_remaining=len(keep),
                          significant_pathways=len(sig), primary_clusters_still_significant=int(sum(rec.values())),
                          clusters_lost=" ".join(str(k) for k, v in rec.items() if not v)))
pd.DataFrame(loso_rows).to_csv(os.path.join(OUT, "loso_analyses.csv"), index=False)
print("LOSO analyses:", len(sole))

# ------------------------------------------------------------------ Table 5 (clusters)
rows = []
for k, g in base.groupby("cluster"):
    rep = g.iloc[0]
    genes = sorted(set().union(*g.genes))
    arts = set().union(*[mouse_p[x] for x in genes])
    per_article = {a: sum(1 for x in genes if a in mouse_p[x]) for a in arts}
    K, kk = rep.pathway_size, rep.overlap
    rows.append(dict(cluster=k, representative_pathway=rep["name"], pathway_id=rep.pathway, related_pathways=len(g) - 1,
                     genes=" ".join(genes), overlap=kk, pathway_size=K, fold_enrichment=round((kk / n0) / (K / N0), 1), fdr=float("%.2g" % rep.fdr),
                     mouse_articles=len(arts), max_cluster_genes_from_one_article=max(per_article.values()),
                     loso_robust="%d/%d" % (sum(r[k] for r in loso_rec.values()), len(loso_rec)),
                     sensitivity="%d/4" % sum(sens[t][k] for t in sens),
                     sens_detail=" ".join("%s=%s" % (t, "yes" if sens[t][k] else "no") for t in sens)))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "table5_clusters.csv"), index=False)
print(pd.DataFrame(rows)[["cluster", "representative_pathway", "overlap", "pathway_size", "fold_enrichment", "fdr", "mouse_articles",
                          "max_cluster_genes_from_one_article", "loso_robust", "sensitivity"]].to_string())

json.dump(dict(primary=dict(background=N0, input=n0, pathways_tested=len(d0), significant_pathways=len(sig0), clusters=nclust),
               sensitivity=sens_summary, glut1_pde5_mapping_check=mapping_check, loso_analyses=len(sole),
               sens_restricted_background_size=len(BG_MOUSE)),
          open(os.path.join(OUT, "ora_summary.json"), "w"), indent=1)

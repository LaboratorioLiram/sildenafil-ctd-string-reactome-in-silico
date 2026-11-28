# Sildenafil citrate: CTD, STRING and Reactome in silico analysis

Archived inputs, scripts, software environment and complete outputs of the in silico analysis described in the Methods of the manuscript on subchronic sildenafil citrate exposure (liver and kidney). The analysis is exploratory and hypothesis-generating: it uses curated literature records (CTD), whose coverage and publication bias limit what it can show.

Pipeline: CTD records for sildenafil citrate (MeSH D000068677) → harmonisation to human gene symbols → STRING network (35 genes with interactions reported in *Mus musculus*) with Louvain communities → Reactome over-representation analysis, pathway clustering, sensitivity analyses and leave-one-study-out → Supplementary Figure S1.

## Layout

| Path | Content |
|---|---|
| `scripts/` | The seven scripts (`01` to `07`), shared helpers (`common.py`, `ora.py`) and `run_all.py` |
| `inputs/` | `Supplementary_Table_S1_genes_CTD.xlsx`: the gene-mapping table archived with the manuscript (frozen reference) |
| `outputs/` | All results (listed below) |
| `data_raw/` | Created by `01_fetch_inputs.py`; the public source files (not stored here; checksums in `outputs/input_manifest.tsv`) |

## Run

```
pip install -r requirements.txt
python scripts/run_all.py
```

| Script | What it does |
|---|---|
| `01_fetch_inputs.py` | Downloads CTD chemical-gene interactions, the NCBI human gene annotation and Reactome release 97 (`ReactomePathways.gmt`); writes SHA-256 checksums |
| `02_ctd_sildenafil.py` | Extracts the sildenafil records, maps genes to human symbols, lists excluded identifiers and compares everything with the frozen Table S1 |
| `03_string_network.py` | STRING (version 12.5, *Homo sapiens*, minimum confidence 0.700, no additional interactors), network metrics, Louvain communities (seed 42) |
| `04_reactome_ora.py` | Reactome over-representation analysis, pathway clustering, four sensitivity analyses, leave-one-study-out, Table 5 |
| `05_figure_S1.py` | Supplementary Figure S1 (PNG and PDF) |
| `06_environment.py` | Writes `outputs/environment.txt` (Python and package versions, parameters, seeds, input checksums) |
| `07_verify_against_manuscript.py` | Compares each number in the manuscript with the reproduced value |

## Outputs

| File | Content |
|---|---|
| `gene_mapping_table.csv` | One row per CTD identifier (79): organisms, human symbol, mapped, primary set, articles and PMIDs, note |
| `excluded_identifiers.csv` | The two identifiers that could not be mapped (GLUT1, Gene ID 38109; PDE5, Gene ID 582146) |
| `sildenafil_ctd_records.csv` | The 181 CTD records for sildenafil citrate |
| `comparison_with_frozen_S1.txt` | Agreement of the re-extracted table with Supplementary Table S1 |
| `string_edges.tsv`, `string_ppi_enrichment.json`, `string_version.json`, `network_metrics.json`, `node_table.csv`, `louvain_communities.csv` | STRING network and its analysis |
| `ora_primary_all_tested.csv`, `ora_primary_significant_clustered.csv` | Complete primary enrichment output: every tested pathway with overlap, P, FDR and genes; and the significant pathways with their cluster |
| `ora_sens_*_all_tested.csv`, `ora_sens_*_significant_clustered.csv` | The same for the four sensitivity analyses (`all_organisms`, `records_ge2`, `direct_record`, `mouse_ctd_background`) |
| `ora_check_glut1_pde5_mapped_*.csv` | The primary analysis repeated with GLUT1 assigned to SLC2A1 and PDE5 to PDE5A (see below) |
| `loso_analyses.csv` | The 12 leave-one-study-out analyses |
| `table5_clusters.csv` | Table 5 of the manuscript with the sensitivity detail per analysis |
| `background_reactome_annotated_genes.txt`, `background_restricted_mouse_ctd_genes.txt` | The two background gene sets |
| `ora_summary.json` | Counts of each analysis |
| `Figure_S1_STRING_network.png`, `.pdf` | Supplementary Figure S1 |
| `input_manifest.tsv`, `environment.txt` | Source files with checksums; software environment |
| `verification_against_manuscript.csv` | Reported value vs reproduced value for 97 numbers |

## Why GLUT1 and PDE5 were excluded

GLUT1 (CTD Gene ID 38109) and PDE5 (Gene ID 582146, no organism recorded) are not entries of the NCBI human gene annotation, so the mapping to a human symbol is not given by the CTD record. SLC2A1 and PDE5A are already present as separate CTD entries with their own interaction records. Assigning GLUT1 and PDE5 to them would have been an inference that merges records which CTD keeps apart. Both entries are therefore excluded and listed in `outputs/excluded_identifiers.csv`; the PMID of the excluded PDE5 entry (21714539) is not counted among the 56 articles of the 77 mapped genes.

Effect of the exclusion: when GLUT1 (one *Mus musculus* record, PMID 38059649) is assigned to SLC2A1 and PDE5 to PDE5A and both are added to the 35 primary genes, the over-representation analysis gives the same 24 pathways in the same 12 clusters, with no additional pathway (`ora_summary.json`, key `glut1_pde5_mapping_check`).

## Reproducibility notes

1. **CTD file date.** The manuscript used the CTD interaction file of 29 September 2026. CTD overwrites its files every month, so this run used the file in `outputs/input_manifest.tsv` (Last-Modified 29 October 2026). For sildenafil citrate the result is identical: all 79 identifiers, all 77 human symbols, all article counts and all PMIDs agree with Supplementary Table S1 (`comparison_with_frozen_S1.txt`). The SHA-256 of the September file recorded in the Methods cannot be verified.
2. **Reactome.** Release 97 is archived and is read from `ReactomePathways.gmt`. Its 11,990 genes and the pathway sizes agree with Table 5.
3. **Software versions.** The Methods state NumPy 2.5 and NetworkX 3.7; this run used NumPy 2.4.4 and NetworkX 3.6.1 (`outputs/environment.txt`). Results do not depend on this: the Louvain partition is the same for seed 42.
4. **Layout of Supplementary Figure S1.** Edges, edge weights, communities and colours come from the data. Node positions are only a layout: they start from the arrangement of the earlier version of the figure and are moved apart as far as needed to avoid overlaps with the larger labels (`scripts/05_figure_S1.py`).

## Agreement with the manuscript

`outputs/verification_against_manuscript.csv` compares 97 reported numbers with the reproduced values. 96 agree, including the CTD and mapping counts, the STRING network (109 edges, 19 expected, P = 6.3 × 10⁻⁴⁵, hubs, communities), the 24 significant pathways in 12 clusters, every row of Table 5 (overlap/size, fold enrichment, FDR, articles, leave-one-study-out, sensitivity) and the four sensitivity analyses (all organisms, restricted background, at least 2 records, direct record). One does not agree and is shown, not adjusted:

| Item | Manuscript | Reproduced | Comment |
|---|---|---|---|
| Restricted background size | 10,407 | 10,405 | The mapping of mouse records to human genes is not fully specified; the difference is 2 genes and the number of recovered clusters (10) is the same |

Operational definitions that the Methods leave open (stated in `scripts/04_reactome_ora.py`):

- **At least 2 records:** records in any organism, among the 77 mapped genes (36 genes).
- **Direct record:** applied to the 35 primary genes and their *Mus musculus* records only. A gene qualifies when at least one mouse record has an action other than expression (activity, binding, cleavage, phosphorylation, localization, import or reaction; 23 genes). The Methods describe this as "activity, binding or post-translational"; read strictly (17 genes, any organism) it recovers 4 clusters, not the 7 reported. The definition used here reproduces the 7 clusters and every Sens. value of Table 5. Many of the "reaction" records describe sildenafil modifying the effect of another chemical, so "direct" here means "not limited to a change in expression", not "direct physical interaction".

## License

MIT (see `LICENSE`). The data files derive from CTD, NCBI Gene, Reactome and STRING and remain subject to their terms.

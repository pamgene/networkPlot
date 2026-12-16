# networkPlot

Pathway-enrich a kinase network and draw its pathway heatmaps: PCSF networks
built by [networkGen](https://github.com/pamgene/networkGen), SIGNOR networks
(nodes CSV with `id`, `name`, `role`), or UKA data directly. Also draws the
interactive page of PCSF networks.

Two halves of one workflow:

- **`enrich_network()`** — pathway enrichment of the network's input kinases
  (`network_roles()`: connector nodes such as PCSF `Hidden` nodes or SIGNOR
  bridges are never tested), returning the pathway tables plus a per-node
  `pathway` annotation. **`enrich_uka()`** runs the same enrichment on UKA
  data directly, per comparison, on the input kinases networkGen's
  `uka_top()` selects. Both use **`enrich_kinases()`**:
  - pathway set: Reactome v2 (`reactome_v2_pathway_table()`, bundled in
    `inst/extdata`, see `data-raw/pathway-data.R`), with mutant/defect
    pathways that duplicate their normal counterpart left out
    (`filter_disease_pathways()`, judged with the run's kinase universe);
  - background: the UKAdb kinases (`ukadb_kinases()`), optionally restricted
    to the network's interactome, in at least one tested pathway;
  - test: one-sided Fisher + Benjamini-Hochberg; one table,
    `pathways_<label>.csv`: every tested pathway with p < 0.1, the selected
    ones marked in `in_selector`.
- **`plot_network()`** — the interactive `visNetwork` HTML, with every style
  choice on **`networkplot_theme()`** (node shapes per type, the diverging
  `LogFC` fill, high-degree highlighting, and edge boldness mapped from
  interaction `cost` or run-frequency `weight`). `plot_pathway_heatmaps()`
  draws the kinase-by-pathway heatmaps: by default the "wrapped" layout (one
  small panel per pathway; one figure per comparison and one per pair of
  comparisons with their shared pathways; `pair_groups` limits the pairs to
  one group, e.g. a UKA Supergroup), or `layout = "classic"`.
  `plot_uka_pathway_heatmaps()` draws them from `enrich_uka()`'s result.

## How the pathway enrichment works

For each pathway, the question is: are more of its kinases in the network than
expected by chance? Four numbers decide that:

| | Meaning | In the CSVs |
|---|---|---|
| **N** | background: UKAdb kinases that the network method knows (`interactome_ids`: STRING or SIGNOR; no restriction in UKA mode) and that are in at least one tested pathway | `background_size` (`_pw_params.csv`) |
| **K** | background kinases in this pathway | `pw_size_ukadb` |
| **n** | the network's input kinases that are in the background | `n_kin_tested` (`_pw_params.csv`) |
| **k** | hits: input kinases of the network in this pathway | `n_hits` |

- `p_value`: the probability of `k` or more hits by chance, one-sided Fisher,
  `phyper(k - 1, K, N - K, n, lower.tail = FALSE)`. By chance you expect
  `n * K / N` hits.
- `fdr`: the p-value corrected for all tested pathways (Benjamini-Hochberg).
- Tested: pathways with `K >= 3` (`min_pw_kin`).
- Selected (`in_selector`): `p < 0.05` and `k >= 3` (`min_n_hits`); when more
  than 20 pathways pass, also `fdr < 0.3`. Of several such pathways with
  exactly the same hits, only the one with the smallest p is selected; its
  `also_matches` names the others. The network page and the heatmaps show the
  selected pathways.

## Heatmap file names

`<comparison>_wrapped.png`, and for two comparisons
`pairwise_overlaps/<comparison 1>_vs_<comparison 2>_overlap_wrapped.png`. The
`classic` layout writes `Kinase_Pathway_heatmap_<comparison>.png`.

## Development

This project uses **R 4.3.0** (`/c/Program Files/R/R-4.3.0/bin/Rscript.exe`).
`ComplexHeatmap` and `circlize` (heatmaps) and `networkGen` (`enrich_uka()`)
are `Suggests` — the functions check for them at call time.

```r
devtools::test()
devtools::check()
```

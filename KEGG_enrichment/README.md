# CPIExtract vs DrugBank KEGG enrichment analysis

This folder contains a self-contained Jupyter workflow for comparing the KEGG pathway enrichment profiles obtained from CPIExtract-derived targets versus DrugBank targets.

The analysis supports Figure 2, panels C and D, of the CPIExtract manuscript, and Figure S2 of its Supplementary Information. (Earlier versions of these files referred to the same panels as Figure 1 panels G and H.)

## Scientific Goal

The central question is whether using CPIExtract target annotations changes the functional interpretation of compounds relative to using DrugBank targets.

For each compound matched between CPIExtract and DrugBank, the workflow compares KEGG pathway enrichment under both target definitions. The comparison is made across three CPIExtract target filtering levels:

- all CPIExtract targets;
- CPIExtract targets with `ave_pchembl >= 3`;
- CPIExtract targets with `ave_pchembl >= 6`.

The pChEMBL filters test whether enrichment differences persist when CPIExtract associations are restricted to stronger compound-target evidence.

## Analysis Steps

1. Load CPIExtract compound-target associations.

   The notebook reads `CPIE_FB_final_v2.csv`, the Comp2Prot output for the FooDB compound list, keeps valid HGNC gene symbols, standardizes identifiers, and uses the DrugBank InChIKey when available for compound matching.

2. Parse or load DrugBank compound-target annotations.

   DrugBank is read from the XML ZIP, or more commonly from the cached parsed table in `cache/`. Human protein targets, InChIKeys, DrugBank IDs, compound names, and ATC codes are retained. Only proteins listed under the DrugBank `targets` role are used; enzymes, carriers, and transporters are excluded.

3. Build target sets for each source.

   CPIExtract target sets are built separately for the three filtering levels. DrugBank target sets are built from curated human targets. Compounds with fewer than the minimum number of targets (5) are excluded from enrichment.

4. Match CPIExtract compounds to DrugBank compounds.

   Matching is based on the full InChIKey; no first-block (structure-only) matching is used. This gives paired CPIExtract and DrugBank target sets for the same compounds, yielding 265 matched compounds without a pChEMBL filter, 177 at `>= 3`, and 97 at `>= 6`.

5. Apply threshold-matched DrugBank filtering.

   For the filtered CPIExtract analyses, DrugBank targets are intersected with the CPIExtract targets available at the same pChEMBL threshold:

   - `all`: CPIExtract all targets vs DrugBank all targets;
   - `pChEMBL >= 3`: CPIExtract targets with `ave_pchembl >= 3` vs DrugBank targets that are also present in that CPIExtract thresholded set;
   - `pChEMBL >= 6`: CPIExtract targets with `ave_pchembl >= 6` vs DrugBank targets that are also present in that CPIExtract thresholded set.

   This avoids comparing a filtered CPIExtract target set against an unfiltered DrugBank target set. Note that, as a consequence, the filtered DrugBank target sets are always subsets of the filtered CPIExtract target sets, and many fall below the five-gene minimum, so the filtered comparisons favour CPIExtract by construction. This is stated in the manuscript SI.

6. Run or load KEGG enrichment.

   Enrichment is performed with Enrichr through `gseapy` using the `KEGG_2021_Human` gene set library. By default, the notebook loads the precomputed enrichment table in `tables/`, so it does not need to contact Enrichr.

7. Compute CPIExtract minus DrugBank enrichment differences.

   Adjusted p-values are converted to `-log10(adj. p-value)`. Non-significant pathway enrichments (adjusted p > 0.05) are set to zero before comparing sources, as are pathways not returned for a source. The main quantity is:

   `delta = -log10(adj. p-value)_CPIExtract - -log10(adj. p-value)_DrugBank`

   Positive values indicate stronger pathway enrichment under CPIExtract targets; negative values indicate stronger enrichment under DrugBank targets.

8. Classify significance switching.

   Each compound-pathway pair is classified as:

   - `CPIExtract only`;
   - `DrugBank only`;
   - `Significant in both`;
   - `Neither`.

   For the significance-switching panel, `Neither` pairs are excluded and percentages are computed over the retained significant classes.

9. Annotate natural versus drug compounds.

   Because every compound in this analysis is drawn from FooDB, a compound is treated as natural if it carries a nutritional ATC code (prefix `A11` or `V06`) **or** has no ATC code at all, after manual exclusion of 34 compounds that are not natural food constituents: laboratory reagents, synthetic research compounds, synthetic substrate analogues, semi-synthetic derivatives, an agrochemical, and a synthetic food additive. All remaining matched compounds form the drug compound group.

   This gives 98 natural and 167 drug compounds. Every matched compound, its ATC codes, its assigned group, and the rule applied are listed in `tables/natural_compound_classification.csv`.

   An earlier version of this workflow assigned a compound to the natural group only if it carried an `A11` or `V06` ATC code, which placed 7 compounds in the natural group and 258 in the drug group, grouping 126 uncoded food constituents with the drugs. The tables and panels in this folder reflect the updated rule; the enrichment results themselves are unchanged.

## Final Panels

- Panel C: `figures/figure_2_panel_C_delta_kegg_enrichment_distribution.svg`

  Distribution of CPIExtract minus DrugBank KEGG enrichment differences across CPIExtract target filters. Independent of the compound grouping, so unchanged by the regrouping above.

- Panel D: `figures/figure_2_panel_D_significance_switching_natural_vs_drug.svg`

  Mirror bar plot showing significance class percentages for natural compounds versus drug compounds, with compound counts beside each group label and pair counts below each tick.

PNG and PDF versions are also written for convenience.

## Folder Contents

- `cipextract_drugbank_kegg_enrichment.ipynb`: sequential Jupyter notebook.
- `data/`: raw input files required by the notebook.
  - `CPIE_FB_final_v2.csv`
  - `drugbank_all_full_database.xml.zip`
- `cache/`: parsed DrugBank cache and KEGG pathway annotation cache.
- `tables/`: precomputed enrichment table and tables regenerated by the notebook.
  - `all_enrichment_results_all_thresholds_threshold_matched_db.csv`
  - `delta_enrichment_cpie_minus_drugbank_long_annotated.csv`
  - `significance_switching_cpie_vs_drugbank_by_threshold_FULL.csv`
  - `significance_switching_cpie_vs_drugbank_by_threshold_NON_NEITHER.csv`
  - `matched_compounds_{all,pchembl_ge_3,pchembl_ge_6}_threshold_matched_db.csv`
  - `natural_compound_classification.csv`
  - `figure_2_panel_C_delta_distribution_summary_by_threshold.csv`
  - `figure_2_panel_D_significance_switching_counts.csv`
  - `figure_2_panel_D_significance_switching_percent.csv`
- `figures/`: final panel files in SVG, PNG, and PDF.

## Summary of Results

Percentages are computed over compound-pathway pairs that are significant with at least one source.

| Group | Filter | Compounds | Significant pairs | CPIExtract only | DrugBank only | Both |
|---|---|---:|---:|---:|---:|---:|
| Natural | all | 98 | 4,493 | 59.8% | 7.4% | 32.8% |
| Natural | pChEMBL >= 3 | 54 | 1,719 | 91.2% | 1.9% | 7.0% |
| Natural | pChEMBL >= 6 | 22 | 602 | 96.5% | 0.0% | 3.5% |
| Drug | all | 167 | 7,769 | 59.0% | 8.6% | 32.3% |
| Drug | pChEMBL >= 3 | 123 | 3,673 | 77.0% | 2.2% | 20.8% |
| Drug | pChEMBL >= 6 | 75 | 1,506 | 62.5% | 2.5% | 35.0% |

## Reproducibility

Open `cipextract_drugbank_kegg_enrichment.ipynb` from this folder and run all cells from top to bottom.

The two main reproducibility switches are:

- `FORCE_REPARSE_DRUGBANK = False`

  Uses the parsed DrugBank cache at `cache/drugbank_compounds_targets_atc_inchikey_v2.csv`.

  Set this to `True` only if you want to rebuild the parsed DrugBank table from `data/drugbank_all_full_database.xml.zip`. This is useful if the DrugBank ZIP changes, if the parsing logic is modified, or if you want to verify the parsed cache from scratch.

- `RUN_ENRICHMENT = False`

  Uses the precomputed threshold-matched enrichment table in `tables/` and does not contact Enrichr.

  Set this to `True` only if you want to recompute enrichment results. Recomputing requires `gseapy` and access to the Enrichr service.

These switches are independent. You can reparse DrugBank without recomputing Enrichr results, although if target sets change, enrichment should be recomputed for full consistency.

The final notebook cell prints a compact run summary and writes:

- `tables/kegg_enrichment_reproducibility_summary.json`, which records the input files, enrichment settings, matched compound counts, and the compound grouping rule;
- `tables/kegg_enrichment_session_info.json`.

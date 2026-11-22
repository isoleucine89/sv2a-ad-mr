# Plasma SV2A and Alzheimer’s disease

Analysis code for a cis-Mendelian randomization (MR) study of plasma synaptic vesicle glycoprotein 2A (SV2A) and Alzheimer’s disease (AD). The discovery analysis combines Kunkle/IGAP and FinnGen R13. All of Us v9 provides an independent outcome sample. Software DOI [10.5281/zenodo.24430871](https://doi.org/10.5281/zenodo.24430871). Code is available under the [MIT License](LICENSE).

## Summary-data MR

Use R and PLINK 2. Start with chromosome 1 GRCh38 summary statistics, one row per variant and allele pair. Align the five plasma sources to the same effect allele and retain their within-source standardized units. Files are comma-separated unless specified.

```sh
Rscript external_mr.R select exposure.csv instruments.csv plink2 reference_prefix EUR.keep
Rscript external_mr.R harmonize exposure.csv instruments.csv outcomes.csv harmonized.csv proxies.csv
Rscript external_mr.R fit harmonized.csv estimates.csv
```

- **Select.** The exposure file needs `rsid,pos_grch38,ea,oa,maf` and paired `beta_` and `se_` columns for `ukb,decode,fenland,aricea,interval`. Supply a PLINK 2 reference prefix and a keep file for the European Phase 3 reference samples. An optional final argument overrides the reference sample file. Clumping uses unphased r² of 0.1 within 10 Mb after five-source eligibility and exposure filtering.
- **Harmonize.** Outcomes need `outcome,rsid,pos_grch38,ea,oa,beta,se`, with binary effects on the log-odds scale. The optional proxy file maps `outcome,requested,rsid` using externally qualified proxies (European r² ≥ 0.8). Both associations use the selected variant.
- **Fit.** Harmonized input contains `outcome,source,rsid,bx,sx,by,sy` and optionally `requested` for the original instrument. Label discovery outcomes `AD_Kunkle` and `AD_FinnGen` for fixed-effect pooling. Fit All of Us separately. The script computes fixed-effect IVW, lead-only, leave-one-out and exposure-uncertainty estimates. An optional final directory supplies signed, effect-allele-aligned LD matrices named `<outcome>.csv`, with rsIDs on both axes.

## Regional, brain and secondary analyses

```sh
Rscript colocalization.R exposure_region.csv outcome_region.csv cc posteriors.csv
Rscript brain_expression.R groups.csv lead_expression.csv
Rscript secondary.R reverse kunkle.csv finngen.csv
Rscript secondary.R phenome endpoints.csv memberships.csv
```

- **Colocalization** uses the R package `coloc`. Both files need `chr,pos,ea,oa,beta,se`. Use the full available harmonized region, `cc` for a case-control outcome or `quant` for a quantitative trait. Optional trailing arguments set the match key (`alleles`, `rsid` or `ref_alt`), marginal prior and exposure variance multiplier. The latter two match keys also require `rsid` or `ref,alt`, respectively. The default marginal prior is 10⁻⁴ and the output includes all four shared-variant priors.
- **Brain expression** takes `cell,level,regional_file,top_file`. Provide the SingleBrain regional and top-eQTL TSVs for seven classes (`class`) and 28 subtypes (`subtype`). Effects at rs45548131 are reported per plasma-SV2A-increasing G allele.
- **Reverse MR** takes independently selected, clumped AD instruments excluding APOE/TOMM40. Supply `rsid,ad_beta,ad_se,sv2a_beta,sv2a_se` aligned to the same allele. **Phenome annotation** takes the FinnGen R13 endpoint panel for rs45548131 (`endpoint,rsid,p`) and Open Targets credible-set memberships (`study_locus_id,study_type,category,target_gene`). Both commands print results to standard output.

## All of Us Researcher Workbench

**:no_entry: AoU-CONTROLLED DATA — Do not download outside workbench**

Run in an authorized Controlled Tier v9 Hail/Spark workspace with NumPy and the BigQuery Python client. Keep `aou_phenotype.sql` beside `aou_replication.py`. The module renders the SQL against the specified CDR to build the EHR cohort. Set `cdr` to the v9 BigQuery project.dataset, `billing_project` to the workspace billing project, `workspace_bucket` to the controlled workspace bucket URL, and `v9_root` to the authorized release URL ending in `/v9`.

```python
# !! AoU-CONTROLLED — DO NOT DOWNLOAD TO LOCAL PC !!
from aou_replication import workbench_inputs, target_calls, analyze, regional_associations

mt_path, samples = workbench_inputs(cdr, billing_project, workspace_bucket, v9_root)
coefficients = analyze(target_calls(mt_path, samples))
regional = regional_associations(mt_path, samples, variants)
```

`coefficients` contains variant-level logistic regression estimates for the primary and six sensitivity definitions. Use converged Wald coefficients and standard errors for MR, matching exposure effects at the actual variant. For regional regression, supply `variants` in position batches as a list of dictionaries containing GRCh38 `position,effect_allele,other_allele` and optional `rsid`. The returned Hail Table supplies regional summary effects for colocalization.

The fields `eligible_cases` and `eligible_controls` count the eligible cohort. The fields `n_case` and `n_control` count participants with a usable genotype for the individual SNP regression. Regional regression retains eligible participants and mean-imputes missing dosages after variant QC.

## Source data

Obtain inputs through the source studies under their access terms. Prepare release-specific downloads, build mappings and allele alignment before running these scripts. The study supplement identifies the plasma resources (UKB-PPP, deCODE, Fenland, ARIC-EA and INTERVAL) and outcome accessions. Primary resources include [NIAGADS NG00075](https://dss.niagads.org/datasets/ng00075/), [FinnGen R13](https://r13.finngen.fi/), [All of Us](https://www.researchallofus.org/data-tools/workbench/), [1000 Genomes Phase 3](https://doi.org/10.1038/nature15393), [SingleBrain](https://doi.org/10.1038/s41588-026-02541-x) and [Open Targets](https://platform.opentargets.org/). This code archive contains no study data.

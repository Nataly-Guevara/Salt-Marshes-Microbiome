# Differential-abundance analyses using ANCOM-BC2

Differential abundance was assessed separately for prokaryotic and fungal communities using ANCOM-BC2. Analyses were performed at both genus and ASV levels, with genus-level analyses treated as the primary taxonomic analysis and ASV-level analyses used as supporting evidence. For genus-level analyses, sequence counts were aggregated to genus after excluding taxa without a resolved genus assignment.

Before each analysis, taxa were required to occur in at least 10% of the samples included in that analysis. The prevalence threshold was calculated separately for each dataset as:

```text
Prevalence threshold = ceiling(0.10 × number of samples)
```

Taxa below this threshold were removed before ANCOM-BC2 modelling. Count data were analysed without rarefaction. Benjamini–Hochberg (BH) adjustment was used to control the false-discovery rate. Structural-zero detection and ANCOM-BC2 pseudo-count sensitivity analysis were enabled. Taxa were classified as robust differential-abundance responses only when they met the adjusted significance criterion and passed the pseudo-count sensitivity procedure. Structural-zero classifications were considered separately from quantitatively modelled differential-abundance results.

## Model A: bulk-soil ecological-condition comparisons

Model A compared Natural, BESE, BARE and Degraded bulk-soil communities. Prokaryotic and fungal communities were analysed independently at genus and ASV levels.

The ANCOM-BC2 fixed-effects model was:

```text
Abundance ~ Site + Ecological_condition
```

Site was included as a fixed adjustment factor. Ecological condition was evaluated using the ANCOM-BC2 global test and pairwise contrasts among Natural, BESE, BARE and Degraded conditions. The analysis-specific 10% prevalence threshold, BH correction, structural-zero detection and pseudo-count sensitivity criteria described above were applied to each taxonomic dataset.

## Model B: rhizosphere ecological-condition comparisons

Model B compared Natural, BESE and BARE rhizosphere communities. Degraded plots were excluded because they did not contain a rhizosphere compartment.

The ANCOM-BC2 fixed-effects model was:

```text
Abundance ~ Site + Ecological_condition
```

Site was included as a fixed adjustment factor. Pairwise comparisons evaluated Natural versus BESE, Natural versus BARE, and BESE versus BARE. Prokaryotic and fungal datasets were analysed independently at genus and ASV levels using the same prevalence, multiple-testing and pseudo-count sensitivity criteria as Model A.

## Model C: paired bulk-soil-rhizosphere comparisons

Model C evaluated differential abundance between paired bulk-soil and rhizosphere samples within Natural, BESE and BARE plots. Only plots for which both soil habitats were available were included.

Analyses were conducted separately within each ecological condition, and the 10% prevalence threshold was recalculated for each condition-specific paired dataset. Pairing of bulk-soil and rhizosphere observations from the same plot was represented using PlotID.

The mixed ANCOM-BC2 model was:

```text
Abundance ~ Site + Soil_habitat + (1 | PlotID)
```

implemented using Site and soil habitat as fixed effects and PlotID as a random intercept. Soil habitat was the focal term and estimated the rhizosphere-versus-bulk-soil abundance response within each ecological condition.

Genus- and ASV-level analyses again used BH correction, structural-zero detection and pseudo-count sensitivity analysis. Only taxa meeting both the adjusted significance and pseudo-count robustness criteria were reported as robust differential-abundance responses.

## Fungal low-prevalence ASV analysis

Because elevated fungal richness in Model B could reflect variation among uncommon ASVs that were excluded by the 10% ANCOM-BC2 prevalence threshold, an additional post hoc prevalence analysis was performed on fungal rhizosphere ASVs.

ASV prevalence was defined as the number of Model B fungal rhizosphere samples in which each ASV was detected. Taxa were classified as:

- Low prevalence: detected in <10% of samples

- Low-prevalence sensitivity set: detected in ≥2 samples but <10% of samples

- Higher prevalence: detected in ≥10% of samples

In the Model B fungal dataset, the primary low-prevalence category therefore comprised ASVs detected in one to four samples, while the sensitivity analysis excluded ASVs detected in only one sample.

For each sample, the number of detected ASVs belonging to each prevalence class was calculated and analysed using negative-binomial generalized linear models:

```text
ASV_count ~ Site + Ecological_condition + log10(LibrarySize)
```

Site and ecological condition were included as fixed effects, and sequencing depth was included as log10-transformed library size because detection of uncommon ASVs is sensitive to sequencing effort.

Ecological-condition effects were evaluated using Type-II likelihood-ratio tests. Estimated marginal means were calculated on the response scale, and pairwise comparisons among Natural, BESE and BARE were Holm-adjusted. Model convergence and Pearson dispersion were examined as diagnostics.

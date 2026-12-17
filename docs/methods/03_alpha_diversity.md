# Alpha-diversity analyses

Alpha diversity was quantified from the non-rarefied, analysis-ready ASV count tables using Chao1 richness and Shannon diversity. Prokaryotic and fungal datasets were analysed separately. Analyses were organised according to three ecological comparisons: Model A compared bulk-soil communities across Natural, BESE, BARE and Degraded conditions; Model B compared rhizosphere communities across Natural, BESE and BARE conditions; and Model C examined paired bulk-soil–rhizosphere differentiation within Natural, BESE and BARE vegetated plots.

## Model A: bulk-soil alpha diversity

Bulk-soil alpha diversity was analysed using linear models with Site and ecological condition as fixed effects. For both Chao1 richness and Shannon diversity, the initial full model included the Site × ecological-condition interaction:

```text
Chao1 ~ Site * Ecological_condition
```

```text
Shannon ~ Site * Ecological_condition
```

where:

```text
Site * Ecological_condition
```

is equivalent to:

```text
Site + Ecological_condition + Site:Ecological_condition
```

The interaction tested whether ecological-condition responses differed among ACP, BASS and TRUG. When the Site × ecological-condition interaction was retained, ecological-condition effects were evaluated within Site using estimated marginal means (EMMs) and multiplicity-adjusted pairwise comparisons. Where an additive model was appropriate, Site remained in the model as a fixed adjustment factor:

```text
Response ~ Site + Ecological_condition
```

Planned contrasts were additionally used to compare Natural bulk soil with the equal-weight mean of BESE, BARE and Degraded soils. These contrasts were estimated from the fitted models using EMMs averaged equally across Sites. Individual contrasts between Natural and each non-reference ecological condition were also evaluated, with Holm adjustment applied to the corresponding family of comparisons.

## Model B: rhizosphere alpha diversity

Rhizosphere analyses included Natural, BESE and BARE samples because Degraded plots lacked vegetation and therefore had no rhizosphere compartment.

For fixed-effect analyses, the initial full model was:

```text
Response ~ Site * Ecological_condition
```

equivalent to:

```text
Response ~ Site + Ecological_condition + Site:Ecological_condition
```

When a Site × ecological-condition interaction was not retained, the additive model was:

```text
Response ~ Site + Ecological_condition
```

Thus, Site was explicitly incorporated into the rhizosphere analyses either as a fixed adjustment factor or, where specified below, as a random intercept.

### Prokaryotic Chao1 richness

Prokaryotic Chao1 richness was analysed using the Site-adjusted additive model:

```text
Chao1 ~ Site + Ecological_condition
```

EMMs were calculated for ecological condition while adjusting for differences among Sites.

### Prokaryotic Shannon diversity

Prokaryotic Shannon diversity was analysed using the Site × ecological-condition model:

```text
Shannon ~ Site * Ecological_condition
```

Ecological-condition effects were therefore evaluated within Site using EMMs and multiplicity-adjusted pairwise comparisons.

### Fungal Chao1 richness

Fungal Chao1 richness was natural-log transformed to improve model assumptions and analysed using:

```text
log(Chao1) ~ Site + Ecological_condition
```

Site was included as a fixed adjustment factor. EMMs were calculated on the model scale and back-transformed to the original richness scale for presentation, while statistical contrasts were evaluated on the transformed scale.

### Fungal Shannon diversity

Fungal Shannon diversity was analysed using a linear mixed-effects model with ecological condition as a fixed effect and Site as a random intercept:

```text
Shannon ~ Ecological_condition + (1 | Site)
```

EMMs and pairwise contrasts among ecological conditions were estimated from the fitted mixed-effects model.

## Model C: paired bulk-soil–rhizosphere alpha diversity

Model C was restricted to vegetated plots for which both bulk-soil and rhizosphere samples were available. Site was incorporated in all analyses. Pairing was accounted for either explicitly using PlotID as a random intercept or by reducing each complete bulk-soil–rhizosphere pair to a single within-plot difference or ratio.

### Prokaryotic Chao1 richness

Prokaryotic Chao1 richness was square-root transformed to improve model assumptions. The paired additive model was:

```text
sqrt(Chao1) ~ Site + Ecological_condition + Soil_habitat + (1 | PlotID)
```

To test whether bulk-soil–rhizosphere differentiation varied among ecological conditions, this model was compared with:

```text
sqrt(Chao1) ~ Site + Ecological_condition * Soil_habitat + (1 | PlotID)
```

where:

```text
Ecological_condition * Soil_habitat
```

represents:

```text
Ecological_condition + Soil_habitat + Ecological_condition:Soil_habitat
```

Site was included as a fixed effect and PlotID as a random intercept to account for paired observations from the same plot. Planned contrasts additionally compared the Natural bulk-soil–rhizosphere response with the mean response across BESE and BARE.

### Prokaryotic Shannon diversity

For prokaryotic Shannon diversity, each complete pair was reduced to a within-plot difference:

```text
Delta_Shannon = Shannon_RZ − Shannon_BS
```

The resulting response was analysed using:

```text
Delta_Shannon ~ Site + Ecological_condition
```

Site was included as a fixed adjustment factor, while pairing was incorporated directly through calculation of one response value per plot.

### Fungal Chao1 richness

Fungal Chao1 richness was represented as the within-plot log rhizosphere-to-bulk-soil ratio:

```text
Log_ratio_Chao1 = log(Chao1_RZ) − log(Chao1_BS)
```

The initial paired model was:

```text
Log_ratio_Chao1 ~ Site + Ecological_condition
```

To account for paired differences in sequencing depth, the depth-adjusted model was:

```text
Log_ratio_Chao1 ~ Site + Ecological_condition + Depth_delta
```

where:

```text
Depth_delta = log10(LibrarySize_RZ) − log10(LibrarySize_BS)
```

Site was included as a fixed adjustment factor and each plot contributed one richness ratio and one corresponding sequencing-depth difference.

### Fungal Shannon diversity

Fungal Shannon diversity was represented as the within-plot difference:

```text
Delta_Shannon = Shannon_RZ − Shannon_BS
```

and analysed using:

```text
Delta_Shannon ~ Site + Ecological_condition
```

Site was retained as a fixed adjustment factor and each complete plot contributed a single paired response.

## Sequencing-depth assessment

Because Chao1 richness can be influenced by sequencing effort, associations between richness and library size were examined for the relevant alpha-diversity datasets. Where sequencing depth was considered relevant to inference, models were re-evaluated with log-transformed library size as an additional covariate.

For analyses of individual samples, the general depth-adjusted model was:

```text
Chao1 ~ Site + Ecological_condition + log10(LibrarySize)
```

or, where the Site × ecological-condition interaction was retained:

```text
Chao1 ~ Site * Ecological_condition + log10(LibrarySize)
```

For paired Model C analyses, sequencing-depth adjustment was based on the within-plot difference in log-transformed library size:

```text
Depth_delta = log10(LibrarySize_RZ) − log10(LibrarySize_BS)
```

Depth-adjusted models were used as sensitivity analyses or as the basis for final inference where sequencing depth materially affected the richness comparison.

## Estimated marginal means, multiple comparisons and model diagnostics

Estimated marginal means and contrasts were calculated using emmeans. Site-adjusted EMMs were used when Site entered the model as a fixed additive factor, and Site-specific EMMs were used when a Site × ecological-condition interaction was retained. For mixed-effects models, EMMs were estimated from the fitted model while accounting for the specified random-effect structure.

Planned contrasts defined a priori were evaluated separately from families of pairwise comparisons. Holm or Tukey adjustment was applied to multiple comparisons as appropriate to each analysis.

Model residuals were examined for approximate normality and homogeneity of variance. Transformations were retained where required to improve model assumptions. Complete model structures, transformations, sequencing-depth adjustments and multiple-comparison procedures are summarised in Supplementary Table S5.

Note: Site was accounted for in all models, either as a fixed adjustment factor or as a random intercept according to the analytical structure. EMMs represent model-adjusted means. Statistical significance was evaluated at α = 0.05.

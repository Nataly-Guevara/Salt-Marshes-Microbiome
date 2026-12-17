# Community composition and multivariate dispersion

Community composition was analysed separately for prokaryotic and fungal communities using Bray-Curtis dissimilarities calculated from ASV-level relative-abundance matrices. Principal coordinate analysis (PCoA) was used to visualise compositional variation. Ordinations were used descriptively and statistical inference was based on PERMANOVA rather than separation observed in the PCoA plots. Lingoes correction was applied to PCoA where required to provide a Euclidean representation of Bray-Curtis distances.

Analyses followed the same three ecological comparisons used for alpha diversity. Model A compared bulk-soil communities across Natural, BESE, BARE and Degraded conditions; Model B compared rhizosphere communities across Natural, BESE and BARE conditions; and Model C examined paired bulk-soil-rhizosphere differentiation within Natural, BESE and BARE vegetated plots.

All PERMANOVA tests used 9,999 permutations. Prokaryotic and fungal datasets were analysed independently.

## Model A: bulk-soil community composition

Bulk-soil community composition was analysed using PERMANOVA with Site entered before ecological condition:

```text
Bray_Curtis ~ Site + Ecological_condition
```

Site was therefore included as an adjustment factor, and the ecological-condition term tested differences among Natural, BESE, BARE and Degraded communities after accounting for Site. Permutations for inference on ecological condition were restricted within Site.

Site and ecological condition contributions to total compositional variation were obtained from the same fitted model. Because permutations were restricted within Site for the ecological-condition test, Site was treated primarily as an adjustment term rather than as the focal inferential effect.

Planned pairwise PERMANOVA contrasts were subsequently performed for:

- Natural vs Degraded

- Natural vs BESE

- Natural vs BARE

- BESE vs BARE

For each pairwise comparison, the model was:

```text
Bray_Curtis ~ Site + Ecological_condition
```

with permutations restricted within Site. The ecological-condition term was tested after accounting for Site, and Holm correction was applied across the family of planned pairwise comparisons.

## Model B: rhizosphere community composition

Rhizosphere analyses included Natural, BESE and BARE samples because Degraded plots lacked a rhizosphere compartment.

The PERMANOVA model was:

```text
Bray_Curtis ~ Site + Ecological_condition
```

Site was entered first, so the ecological-condition term represented compositional differences among Natural, BESE and BARE rhizospheres after accounting for Site. Permutations were restricted within Site.

Site contributions to compositional variation were retained descriptively, whereas inference focused on ecological condition because the restricted permutation scheme did not provide an independent permutation test of Site.

Pairwise PERMANOVA was conducted for all three ecological-condition contrasts:

- Natural vs BESE

- Natural vs BARE

- BESE vs BARE

For each contrast, the model remained:

```text
Bray_Curtis ~ Site + Ecological_condition
```

with 9,999 permutations restricted within Site. Holm correction was applied across the three pairwise PERMANOVA tests within each microbial kingdom.

## Model C: paired bulk-soil-rhizosphere community composition

Model C was restricted to vegetated plots for which matched bulk-soil and rhizosphere samples were available. The paired sampling structure was preserved by restricting permutations within PlotID.

The overall soil-habitat model was:

```text
Bray_Curtis ~ Site + Ecological_condition + Soil_habitat
```

Site and ecological condition were entered before soil habitat as between-plot adjustment factors. Because permutations were restricted within PlotID, inference from this model focused on the soil-habitat term rather than on Site or ecological condition.

To test whether the magnitude of bulk-soil-rhizosphere differentiation varied among ecological conditions, the interaction model was:

```text
Bray_Curtis ~ Site + Ecological_condition + Soil_habitat + Ecological_condition:Soil_habitat
```

equivalent to:

```text
Bray_Curtis ~ Site + Ecological_condition * Soil_habitat
```

with Site retained as an additional adjustment factor.

Permutations for both models were restricted within PlotID using 9,999 paired permutations.Within-condition paired PERMANOVA was then performed separately for Natural, BESE and BARE to test bulk-soil–rhizosphere differentiation within each ecological condition. The model was:

```text
Bray_Curtis ~ Site + Soil_habitat
```

with permutations restricted within PlotID. Site was entered before soil habitat to account for spatial variation among study sites.

Holm correction was applied across the three planned within-condition soil-habitat tests.

## Homogeneity of multivariate dispersion

PERMDISP was used as a diagnostic alongside PERMANOVA to evaluate whether apparent compositional differences were accompanied by differences in within-group multivariate dispersion.

For Models A and B, dispersion was calculated as the distance of each sample to the median group centroid using betadisper, with bias adjustment where specified in the analysis workflow. Pairwise PERMDISP comparisons followed the same ecological-condition contrasts used for pairwise PERMANOVA. Holm correction was applied separately to each family of pairwise PERMDISP tests.

For Model A, the planned dispersion comparisons were:

- Natural vs Degraded

- Natural vs BESE

- Natural vs BARE

- BESE vs BARE

and Site-restricted permutations were used for these pairwise dispersion tests.

For Model B, PERMDISP compared dispersion among Natural, BESE and BARE rhizosphere communities, with pairwise comparisons corresponding to the three ecological-condition contrasts and Holm adjustment applied across the comparison family.

For Model C, dispersion was evaluated across ecological-condition × soil-habitat groups and separately between bulk soil and rhizosphere within Natural, BESE and BARE. PERMDISP was treated strictly as a diagnostic of group dispersion. Unlike the paired PERMANOVA, PERMDISP does not reproduce the PlotID-paired permutation structure and was therefore not interpreted as a paired test of community centroids.

Within-condition Model C PERMDISP tests were multiplicity-adjusted using the Holm procedure.

## Multiple-testing procedures and interpretation

For Models A and B, ecological-condition effects were tested after accounting for Site. Pairwise PERMANOVA and pairwise PERMDISP p-values were Holm-adjusted within their respective comparison families.

For Model C, inference focused on soil habitat and the ecological-condition × soil-habitat interaction because permutations were restricted within paired plots. Site and ecological condition were retained in the models to account for between-plot structure but were not treated as independently permutable effects.

PERMANOVA and PERMDISP were interpreted jointly. A PERMANOVA difference accompanied by a PERMDISP difference was interpreted cautiously because group separation could reflect both differences in community centroids and differences in within-group dispersion.

Complete model structures, sample subsets, permutation restrictions and multiple-testing procedures are summarised in Supplementary Table S6.

Note: Site was accounted for in all PERMANOVA models. For Models A and B, permutations for ecological-condition inference were restricted within Site. For Model C, permutations were restricted within PlotID to preserve paired bulk-soil-rhizosphere observations. Statistical significance was evaluated at α = 0.05.

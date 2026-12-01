# Environmental associations with microbial community composition

Associations between measured soil physicochemistry and microbial community composition were evaluated separately for bulk-soil prokaryotic, bulk-soil fungal, rhizosphere prokaryotic and rhizosphere fungal communities.

The environmental predictor set comprised six soil variables:

- moisture;

- temperature;

- pH;

- ammonium (NH₄);

- phosphate (PO₄); and

- redox potential.

Analyses were restricted to samples with complete observations for all six variables. Ammonium and phosphate were natural-log transformed before analysis; log1p was used where non-positive values prevented direct logarithmic transformation. All environmental predictors were subsequently standardised to zero mean and unit variance.

Potential collinearity among environmental predictors was evaluated using pairwise Spearman correlations and variance inflation factors (VIFs). Absolute Spearman correlations ≥0.70 were flagged for inspection, and VIF ≥10 was used as the threshold for problematic multicollinearity.

Microbial ASV tables were converted to relative abundance and Bray–Curtis dissimilarities were used for constrained community analyses.

## Environmental associations after accounting for Site and ecological condition

To quantify the component of microbial community variation associated with measured soil physicochemistry independently of Site and ecological condition, partial distance-based redundancy analysis (db-RDA) was performed separately for each microbial group and soil habitat.

The general model was:

```text
Community ~ Moisture + Temperature + pH + log(NH4) + log(PO4) + Redox + Condition(Site + Ecological_condition)
```

where environmental predictors were entered in their standardised form.

The six-variable environmental set was first evaluated jointly. Marginal tests were subsequently used to evaluate the association of each environmental variable while accounting simultaneously for the other five environmental variables, Site and ecological condition.

Statistical significance was evaluated using 9,999 permutations restricted within Site. Raw and adjusted R² were calculated using RsquareAdj, with adjusted R² used to summarise the proportion of variation attributable to the constrained predictor set after accounting for model complexity.

P-values from marginal environmental tests were adjusted using the Benjamini–Hochberg procedure separately within each of the four microbial datasets.

## Ecological-condition associations after accounting for soil physicochemistry

Reciprocal partial db-RDA models were used to determine whether ecological condition remained associated with microbial composition after accounting for Site and the complete measured environmental set.

The general reciprocal model was:

```text
Community ~ Ecological_condition + Condition(Site + Moisture + Temperature + pH + log(NH4) + log(PO4) + Redox)
```

with environmental variables entered in their standardised form.

In these models, ecological condition was the focal constrained predictor, while Site and the six measured environmental variables were conditioned out. Significance was evaluated using 9,999 permutations restricted within Site, and raw and adjusted R² were calculated for the ecological-condition component.

These reciprocal analyses were used to distinguish statistically identifiable associations with measured soil physicochemistry from those associated with ecological condition. Because ecological condition and soil properties covaried in the observational field setting, the resulting components were interpreted as conditional statistical associations rather than independent causal effects.

## Descriptive environmental fitting

Environmental fitting was additionally used to visualise physicochemical gradients in ordination space. Bray-Curtis principal coordinate analysis (PCoA) was calculated from the corresponding relative-abundance community matrices, and the six standardised environmental variables were fitted to the ordination using envfit.

envfit significance was evaluated using 9,999 permutations restricted within Site, and p-values were BH-adjusted within each microbial dataset. Vector directions and r² values were used descriptively to indicate the strength and orientation of environmental associations with the ordination configuration. These r² values were not interpreted as independent proportions of community variation explained.

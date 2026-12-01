# Statistical analysis of soil physicochemistry and vegetation

## Soil physicochemical variables

Soil physicochemical variables were analysed separately using linear models that included Site and ecological condition as fixed effects. Ecological condition comprised Natural, BESE, BARE and Degraded plots. The general model structure was:

```text
response ~ Site + ecological condition
```

Volumetric soil moisture was analysed as a proportion and converted to percentage values for presentation. Temperature, pH and redox potential were analysed on their original scales. Ammonium (NH₄) and phosphate (PO₄) concentrations were natural-log transformed before modelling to improve model assumptions.

For each response variable, the overall ecological-condition effect was evaluated from the fitted model using analysis of variance. Estimated marginal means (EMMs) and 95% confidence intervals were calculated using emmeans, adjusting for Site. Pairwise comparisons among ecological conditions were performed using Tukey adjustment for multiple comparisons. For NH₄ and PO₄, EMMs and confidence intervals were back-transformed to the original response scale for presentation. Pairwise contrasts for these variables were evaluated on the log scale and may additionally be expressed as exponentiated ratios on the original scale.

Residual distributions and homogeneity of variance were assessed for each fitted model. Transformations were retained where required to improve conformity with model assumptions.

## Vegetation variables

Formal vegetation comparisons were restricted to the BESE and BARE restoration treatments because Natural plots represented established reference vegetation, whereas Degraded plots contained no transplanted vegetation. Vegetation cover, maximum plant height, and the proportions of green, brown and red foliage were analysed separately using linear models including Site and restoration treatment as fixed effects:

```text
response ~ Site + restoration treatment
```

No transformations were applied to the vegetation responses. Treatment effects were evaluated using analysis of variance, and site-adjusted EMMs and 95% confidence intervals were calculated using emmeans. The BESE-BARE contrast was estimated for each response. Because only two restoration treatments were included, there was a single treatment contrast within each response variable; Tukey-adjusted and unadjusted pairwise p-values are therefore identical.

Residual distributions and homogeneity of variance were assessed for each vegetation model. One height observation from a BASS-BESE plot was treated as missing because the recorded value of zero was inconsistent with the non-zero vegetation cover and foliage-colour measurements recorded for the same plot.

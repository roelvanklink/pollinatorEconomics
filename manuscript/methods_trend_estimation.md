# Methods: estimating trends in wild pollinator abundance and pollination service

*Draft, 2026-12-04. This replaces the trend-estimation part of the methods only. Data selection and the economic
model are described elsewhere in the manuscript. References in [brackets] are still to be inserted.*


## Data selection
add: Managed honeybees (*Apis mellifera*) were excluded from all bee counts;
  native *Apis* species were kept as wild pollinators.

## Statistical model

We estimated trends in pollinator abundance with hierarchical generalised linear mixed models, fitted with
integrated nested Laplace approximation in R-INLA [Rue et al. 2009]. The response was the number of individuals counted
per plot and year (per sampling period where a dataset had more than one per year). Counts were modelled with a
negative binomial distribution, with a separate overdispersion parameter for each dataset, because sampling methods
and count magnitudes differ strongly between datasets.

The random-effect structure was based on the nested design of the data, as in Van Klink et al. [2020]:

- random intercepts for dataset, for location within dataset and for plot within location;
- random slopes on year at the same three levels. Slopes for location and plot were included only for datasets with
  more than one location or plot;
- a random intercept for sampling period, for datasets with more than one sampling period per year;
- An addition to the previously used random-effect structure is an independent random effect for each dataset × year combination. This absorbs year-to-year fluctuations shared by all
  plots of a dataset (for example due to weather effects), which would otherwise be treated as independent information and
  make the trend estimates overconfident.

Year was centred, so the slopes are log-linear rates of change. All rates were converted to percentage change per year
as (exp(β) − 1) × 100.

We used penalised-complexity priors on all random-effect standard deviations [Simpson et al. 2017]:
P(σ > 1) = 0.5 for the intercepts and P(σ > 0.05) = 0.5 for the slopes, the latter corresponding to a 50% prior
probability that datasets differ in trend by more than about 5% per year.

## Continent trends

Continental trends were estimated with fixed slopes for each region: Asia, Europe, Latin America (Central and
South America) and North America. Africa and Oceania were excluded from the regional models because of data scarcity
(3 datasets in total). In the economic model, the global
trend is used for these regions. The regional model contained 44 datasets (Asia 7, Europe 21, Latin America 9, North
America 7; 9533 observations), the global model 48 datasets (9729 observations).


## Pollination service index

To approximate changes in pollination service, we accounted for the partial contributions of the different pollinator groups (bees, butterflies, hoverflies, moths). 
We did this by weighting the groups by their pollination effectiveness per flower visit, relative to bees: bees 1, butterflies 0.44, hoverflies 0.43, moths 0.30 [REF for the
effectiveness values]. 

We first calculated the trend per pollinator group  by extending the continent model with:
- a random slope per group;
- a random slope per group × region combination (the deviation of a group's trend in a region from the sum of the
  continental and the group trend);
- a random intercept per dataset × group, because some datasets report two groups from the same plots.

The trend of group *g* in region *r* is then the sum of the regional slope, the group slope and the group × region
deviation. With partial pooling, combinations with few data points are drawn towards the regional and the group trend. For
combinations without any data, the deviation comes from its prior, and the trend is the sum of the regional and the
group trend, with correspondingly wide credible intervals.

Two additional choices made these estimates identifiable and robust:

1. The group × region deviations were constrained to sum to zero within each region and within each group. Without
   these constraints, the deviation of one combination can equally well be expressed as a shift of the regional or
   group slope with compensating deviations elsewhere. With them, the regional slope is the average trend of the
   groups in that region, and the deviations are a pure interaction.
2. Group × region combinations represented by a single dataset received no deviation of their own. With one dataset,
   a deviation specific to that dataset cannot be distinguished from a deviation of the group in the whole region. We
   therefore attributed it to the dataset (through its random slope), and estimated the trend of that combination
   from the regional and the group trend, as for combinations without data. This applied only to bees in Asia,
   represented by one dataset from Pakistan [Khan et al. 2022].

These constraints did not change the fit to the data: the log pseudo-marginal likelihood (LPML, the sum of log conditional
predictive ordinates) was the same as without them (difference −5, SE 8). Both models with group terms fitted
considerably better than the model without (LPML difference +104, SE 16, after excluding observations whose
predictive ordinates could not be computed reliably). The global model was extended in the same way, with a group
slope constrained to sum to zero over the four groups.

we then combined the group trends into a weighted index per region:

> service trend(r) = Σ_g w_g · trend(g, r) / Σ_g w_g

where *g* runs over the groups with data in that region. 

The index was computed on the log scale, from 1000 samples of the joint posterior distribution of the group trends.
Its credible intervals therefore account for the correlation between the group trends.

## Inference and reporting

Hyperparameters were set at their posterior mode (empirical Bayes integration in R-INLA), which slightly
underestimates the width of credible intervals. All estimates are reported as posterior means with 90% credible
intervals. For the economic model, we provided the posterior samples of the group × region trends in addition to the
weighted index, so that group-specific weights can be applied per crop.

---

## Notes for the authors (not for the manuscript)

not used text from AI: 


As an alternative, we multiplied the effectiveness weights by visitation frequency relative to
bees, so that the weights approximate each group's share of pollination service. The visitation values were taken from
the dataset compiled by Page et al. [2021]: the median, across studies, of each group's visitation rate relative to
that of non-*Apis* bees in the same study (butterflies 0.17, flies 0.51, moths 0.23). With both factors combined, bees
account for about three quarters of the service weight. The visitation values rest on few studies, and are likely to
differ between crops, so we present this weighting as a sensitivity analysis.





- **[REF] for the effectiveness weights:** they are hard-coded as "Anne's weights" in the analysis code. Their
  published source has to be cited.
- **Honeybees (decided 2026-12-16):** managed *Apis mellifera* is excluded. It was removed from the Pakistan bee
  counts (19% of bees; Table 3 of Khan et al. 2022) and from Georgia (3 individuals). Native *Apis* species in
  Pakistan count as wild bees. Cardoso, Martins and Michigan already exclude it; the other bee datasets have none.
  Possible sentence for the methods: ""
- **Model choice:** the dataset × year term was chosen over an AR1 term per plot in an earlier comparison (step 6).
  That comparison included observations whose predictive ordinates failed, and should be rechecked before we cite
  numbers for it (see the TODO).
- **Sensitivity analyses** that could be added to the supplement:
  - excluding Pakistan (done);
  - the dataset groupings suggested in Gaume's comments (Swengel datasets and British butterflies as one dataset each;
    not yet refitted);
  - the threshold for own group × region deviations (k = 2 vs 3).
- **Unweighted regional and global trends** (sent on 2026-12-04) come from the same models without the group terms.
  If the paper reports them, add one sentence saying so.
- **Changed from the earlier draft methods:** the weighting no longer uses weights inside the model, nor dummy
  studies for missing groups, as in the January 2025 draft. The paragraph on that in `draft methods.docx` should be
  replaced.
- **Kept out on purpose:** nothing here describes the reconstruction of insectChange2.0, which will be published
  separately.

# Quantitative analysis results: GDELT misinformation-related media coverage

## Research questions and hypotheses

**RQ1:** How did relative misinformation-related headline coverage, geographical mentions and thematic patterns vary across the October–December periods of 2019, 2020 and 2022?

**RQ2:** How did document tone and digital-context indicators vary across the selected periods, and which themes, organisations and media sources were associated with the coverage?

The three non-directional alternatives were evaluated as follows: H1, adjusted relative coverage rates differ across selected years; H2, adjusted average GDELT tone differs across years; H3, adjusted probability of the digital-context indicator among core candidate articles differs across years. The associated nulls are equality of the relevant year effects. This analysis plan is not a preregistered study. Exploratory network, geographical and text outputs do not test causation or truthfulness.

## Descriptive results

| Year | Eligible URL-days | Core articles | Rate per 10,000 | Digital-context articles (%) | Mean GDELT tone |
|---|---:|---:|---:|---:|---:|
| 2019 | 647,745 | 294 | 4.54 | 187 (63.6%) | -3.58 |
| 2020 | 485,071 | 424 | 8.74 | 296 (69.8%) | -3.81 |
| 2022 | 392,115 | 293 | 7.47 | 212 (72.4%) | -4.31 |
| Total | 1,524,931 | 1,011 | 6.63 | 695 (68.7%) | — |

All 276 selected dates are represented. There are 243 days with all four effective slots retrieved and exactly 60 common complete calendar dates in each of the three years (180 matched day observations, 651 core articles). Among the matched dates, rates are 4.48, 8.59 and 6.58 per 10,000 eligible URL-days. The 1,011 core matches are distinct URLs; the larger denominator is URL-days in sampled accessible archives, not verified cases or unique articles across the complete historical population. GDELT tone metadata is complete for the core group; country mentions are available for 814 and organisation metadata for 900 core articles.

## Primary statistical models

The main analysis uses all retrieved dates. For H1, a Poisson quasi-maximum-likelihood model uses the daily core count as the response, log eligible URL-day exposure as the offset, categorical year indicators (2019 reference) and month indicators (October reference). The estimand is an incidence rate ratio for media coverage; unequal volumes are accounted for by the offset. Cluster-robust scores grouped into non-overlapping year-specific seven-day periods (anchored 1 October) provide inference rather than a naive Poisson variance; the Pearson dispersion is 2.75. H2 uses linear regression for document tone and H3 logistic regression for the binary digital-context flag. Both use the year and month indicators and two-way source-domain and year-seven-day-period cluster covariance. The time cluster count is 42 for the main analyses. The covariance combines source and time score meats and subtracts the intersection contribution, with finite cluster corrections; Wald and contrast tests use approximate F/t inference and conservative degrees of freedom of the smaller cluster count minus one. Holm adjustment is applied to the three primary omnibus tests, and separately to the three year contrasts within each model. The provided 95% intervals are pointwise cluster-robust intervals, not simultaneous Holm-adjusted intervals. The primary coefficients were independently checked against iterative reweighted least squares/normal-equation solutions.

| Hypothesis | Main omnibus F(2,41) | Raw p | Holm-adjusted p | Interpretation |
|---|---:|---:|---:|---|
| H1 Coverage rates | 13.673 | 0.0000282 | 0.0000846 | Evidence for a difference |
| H2 Average tone | 1.766 | 0.1838 | 0.2360 | Insufficient evidence of a difference |
| H3 Digital-context probability | 2.253 | 0.1180 | 0.2360 | Insufficient evidence of a difference |

### H1 rate contrasts

| Contrast | Adjusted incidence rate ratio | Pointwise 95% CI | Holm p |
|---|---:|---:|---:|
| 2020 vs 2019 | 1.935 | 1.493–2.507 | 0.0000211 |
| 2022 vs 2019 | 1.652 | 1.236–2.207 | 0.00230 |
| 2022 vs 2020 | 0.854 | 0.652–1.117 | 0.2413 |

Relative topic coverage was about 93.5% higher in 2020 than 2019, adjusting for month. The relative 2022 rate was also higher in the primary model, but the 2022 vs 2019 contrast loses significance after Holm adjustment on matched complete dates (IRR 1.471, p=0.0674). The 2020 vs 2019 contrast remains significant on matched dates (IRR 1.917, Holm p=0.000638). The matched-date omnibus result is p=0.000942. The broader headline screen, complete days only, fourteen-day clustering and a pool of 5,932 domains present across all three years also support the general H1 difference. The common-source restriction holds the source pool constant but not each source's contribution; it is not a source-fixed-effects model. No causal claim follows from differences between selected years.

### H2 tone contrasts and H3 digital context

Tone is negative on average in all years. The primary adjusted comparison 2022 vs 2019 is -0.745 tone points (95% CI -1.567 to 0.077, Holm p=0.223); the primary model does not support rejection of H2's null. The unadjusted exploratory Kruskal–Wallis rank test is H=11.399, p=0.00335, epsilon-squared=0.0093 (small rank effect). That analysis ignores source/time clustering and month adjustment and tests ranks rather than adjusted means, so the significant unadjusted result must not be substituted for the primary inference. All tone primary pairwise contrasts are non-significant after Holm adjustment. The matched-date and repeated-headline sensitivity analyses also do not provide robust omnibus evidence (p=0.569 and 0.113 respectively).

The digital-context proportion rises descriptively from 63.6% to 72.4%; the adjusted 2022 vs 2019 odds ratio is 1.489 (95% CI 0.973–2.279, Holm p=0.197). The primary adjusted evidence is insufficient to conclude a year effect. The matched-date digital omnibus reaches an unadjusted p=0.0330, but its three pairwise year contrasts are all non-significant after Holm adjustment. The longer time-cluster sensitivity omnibus is p=0.236. The sensitivity result is reported transparently and H3 is considered inconclusive rather than confirmed. Failure to reject a null is not proof that the years are identical. A digital-context indicator represents article/theme co-occurrence, not proven cyber-enabled misinformation or actual diffusion.

## Quantitative NLP and exploratory themes

Headline normalisation and deduplication within year reduced the corpus from 1,011 URL records to 780 distinct normalised headline-year records. After removing English stopwords and generic/selection words and requiring a term to occur in at least three documents, 35 titles had zero modelled features and were excluded. The retained 745 titles have 485 unigram/bigram features. TF-IDF uses sublinear term frequency and L2 normalisation. The most prominent non-selection terms include election, covid, media, trump, facebook, twitter, campaign, spreading, social and social media. Non-negative matrix factorisation models with 3–8 topics and four fixed random seeds each were fitted. For each k, the fit with lowest reconstruction error was retained; candidate eligibility required all four runs to converge, minimum topic share >=5% and mean Hungarian-matched topic cosine similarity >=0.60; highest mean top-eight-term normalised pointwise mutual information (NPMI) determined k among eligible candidates. The selected six-topic model has mean matched cosine 0.942, minimum topic share 13.0% and coherence NPMI -0.0055. This near-zero coherence is weak despite high numerical seed stability. It is appropriate to describe the six outputs as exploratory term groupings, not six validated semantic categories. They include social media, election day, COVID/vaccine, law/Singapore/Facebook, Twitter/policy and Trump/campaign. Topic proportions are calculated over modelled headline-year records, not all 1,011 articles. Exact-title deduplication cannot fully remove syndicated or near-duplicate content.

## Geographical, source and network findings

The five most frequent location mentions are the United States (473 core articles), Russia (193), United Kingdom (136), China (134) and India (76). These counts permit multiple country mentions within a single article and do not indicate publication country or the location of a verified misinformation event. FIPS code labels derive from the official GDELT lookup. The 197 articles lacking country information are not allocated to a country. Coverage is spread across 686 source domains, with the ten most represented accounting for 10.98% of core articles; 530 domains contributed only one core match. This illustrates dispersed topic coverage, not the trustworthiness of publishers. The matched denominator and per-source rates are available in `source_coverage.csv` but rare denominators should not be interpreted as reliable rankings or risk scores.

The network analyses are descriptive co-mention graphs across the 1,011 distinct core URLs. The 12 most frequently observed codes/entities (minimum five articles) are selected for each network. For the theme network, broad `TAX_` and `WB_` taxonomy codes are excluded to reduce redundancy; for organisations, exact country names from the FIPS lookup are excluded to reduce obvious automated extraction ambiguity. Links require at least five shared articles and Jaccard overlap >=0.05. All qualifying links are supplied; figures display the 20 strongest for readability. Degree and weighted strength are descriptive within these selected-node graphs, not whole-internet centrality. Facebook and Twitter were co-mentioned in 206 articles (Jaccard 0.417); these names appearing together cannot establish actual coordination, malicious activity, dissemination or culpability. The GDELT organisation field itself can contain automated entity recognition errors.

## Business analytics implications and limitations

A monitoring team could use normalised coverage per 10,000 eligible URL-days and a complete-slot indicator to avoid confusing changing news volumes with changing topic attention. A dashboard should report completeness, uncertainty and digital-related context separately from verified claim status. Relative spikes may be used to prioritise human review, not label sources or individuals as false-information actors. The sample is a stratified temporal sample of published, accessible GKG archives, not all news or social media content. Fifty-three effective archive slots remained unavailable, mainly in 2020; period coverage and source composition may be unequal even after adjustment. Results relate only to selected October–December windows. Keywords identify subject coverage with no ground-truth misinformation labels. Tone is GDELT's automated document-level measure; it is neither fact-checking nor a measure of individual intent. Short title lengths, multilingual coverage restrictions and low topic coherence limit text-model interpretation. No causal effects, complete network, incidence of actual misinformation or prediction accuracy can be inferred. These findings support operational monitoring design and transparent prioritisation for further review rather than automatic accusation or content removal.

## Method references for the analysis

- Cameron, A.C., Gelbach, J.B. and Miller, D.L. (2006) *Robust Inference with Multi-way Clustering*. NBER Technical Working Paper 327. https://doi.org/10.3386/t0327.
- Holm, S. (1979) ‘A simple sequentially rejective multiple test procedure’, *Scandinavian Journal of Statistics*, 6(2), pp. 65–70.
- Lee, D.D. and Seung, H.S. (1999) ‘Learning the parts of objects by non-negative matrix factorization’, *Nature*, 401, pp. 788–791. https://doi.org/10.1038/44565.
- Röder, M., Both, A. and Hinneburg, A. (2015) ‘Exploring the space of topic coherence measures’, *Proceedings of the Eighth ACM International Conference on Web Search and Data Mining*, pp. 399–408. https://doi.org/10.1145/2684822.2685324.
- Salton, G. and Buckley, C. (1988) ‘Term-weighting approaches in automatic text retrieval’, *Information Processing & Management*, 24(5), pp. 513–523. https://doi.org/10.1016/0306-4573(88)90021-0.
- GDELT Project (2015) *GDELT Global Knowledge Graph Codebook v2.1*. Available at: https://data.gdeltproject.org/documentation/GDELT-Global_Knowledge_Graph_Codebook-V2.1.pdf (Accessed: 27 December 2026).
- GDELT Project (n.d.) *Country lookup table*. Available at: https://data.gdeltproject.org/api/v2/guides/LOOKUP-COUNTRIES.TXT (Accessed: 27 December 2026).

## Additional checks of the digital indicator

Among 695 combined positives, 27 were headline-component-only, 395 theme-component-only and 273 both. The headline-only indicator was 25.85%, 35.38% and 25.26% in 2019, 2020 and 2022. Theme metadata were available for 980 of 1,011 articles. Supplementary adjusted logistic models gave Holm-adjusted omnibus p-values of 0.2287 (headline terms), 0.1652 (theme codes, available cases) and 0.2287 (combined, available cases). None was significant at 0.05. Thus the primary H3 conclusion is unchanged, but the descriptive pattern depends on the measure. Country proportions in the supplementary table use denominators of 258, 330 and 226 articles with location metadata, respectively. These are mentions, not the prevalence of misinformation by country.

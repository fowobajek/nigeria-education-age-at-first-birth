# Schooling and first births in Nigeria

16 December 2026 · Original SAP 3 · revision for Journal of Biosocial Science

This is a record of changes to a completed analysis. It is not a registration or a prospective protocol. The 20 October working plan emphasised a mediated proportion. The 22 October revision used restricted mean ages and descriptive components based on attainment observed at interview, with complete cases. The earlier analysis and editorial review remained available during this work.

## Changes prompted by the review

* Reconstruct all six survey pairs from HR and IR files. Check their hashes and cluster maps. For 2008 use state by residence. Form three geography-based pools for the four singleton source strata in 1990 and 2013. Draw by index from all responding PSUs using the Rao–Wu rescaled bootstrap. Use 1,000 common replicates and the same weights throughout estimation, standardisation and direct comparisons. Retain the original minimum of 95% successful refits and record failures by specification.
* Keep the original two-cohort sample and education rule as coded. Derive every flow count. Use the same likelihoods and weights, hold the full-data spline knots fixed within each specification and use both orders of the decomposition. Contrast the two orders in paired draws. Report fitted means, both sets of components and a unitless national ratio for audit. No ratio is interpreted as a causal share. Treat the joint model separately. Repeat the stated checks, flag the redundant survey restriction and show empirical support, rank, sparse strata and censoring.
* The new emphasis on 1980s and 1990s birth cohorts followed inspection of the original Kaplan–Meier estimates. Measure first births by ages 15, 18 and 20 in a common population interviewed at 20 or older. Compare all six zones directly. Examine reached-age and common interview-age samples, records with missing covariates, alternative time boundaries, the 1990 round and observations below the model floor. Retain the cohort curves as a distinct descriptive estimand.
* Intervals for pointwise estimates are empirical percentiles. Use a maximum standardised bootstrap deviation for simultaneous bands across 7 areas × 4 indicators or 15 pairs × 4 indicators for each pair of cohorts. These bands do not correct for selecting an analysis after inspection.

## Additional post hoc checks after inspecting the age-aligned estimates

The pooled 1980s-to-1990s difference by 20 was positive although the estimates in five of six zones were negative. The national sign also differed across common age bands. This motivated the following work.

* Separate the national difference into within-zone change and a change in the distribution of survey weight across zones using the symmetric two-factor identity. Within zones partition change in the same way by attained schooling. Estimate both parts and their uncertainty in the same bootstrap. Compare with the opposite nesting order. These are descriptive identities. Do not equate the composition of pooled survey records with national population composition.
* Repeat the comparison within the single 2023–24 survey, which includes both complete birth decades at ages above 20. Contrast that with the three shared surveys, equal survey weights and the 20–24, 25–29 and 30–34 interview bands. Check coverage in each cell. Retain the estimates regardless of direction.
* All additions are exploratory. No inferential result will be used to select a preferred direction. Do not combine 1990 polygons with subsequent boundary files, infer individual change or assert that schooling preceded birth. No map is planned.


## Matched interview ages and design checks

After seeing the survey coverage and the age-band results, a further comparison was specified before computing it. Compare interviews at completed ages 20–27 in 2008 and 2018. These rounds were ten years apart. Each of the eight entire age intervals belongs to the intended birth decade in both surveys. Assign weight one eighth to each completed age in each survey, within each area. Repeat the national comparison at the mean of the two within-age zone distributions. Retain all milestones and report uncertainty regardless of direction. This check aligns the range and distribution of interview ages and removes within-cohort pooling of rounds. It cannot separate cohort from period or account for reporting error.

Cross-check survey variances of the observed contrasts by first-order linearisation, direct weighted proportions against independent tabulations, product-limit estimates against survfit and model integration against full-grid predictions. Use bootstrap intervals for reporting.

## Prediction and numerical diagnostics

The original survival component assumed proportional hazards. At each milestone, compare the fitted cumulative percentages under each woman’s observed education and covariates with the corresponding directly observed percentages among target-cohort respondents aged at least 20. This is a post hoc, in-sample diagnostic in the age-eligible subset. No hypothesis test is attached. Assess the numerical integration error by halving the time step in the main full-data fit. Use descriptive stability of model intervals across successive halves of the paired draws for quality control only.

## Post hoc sensitivity to the shape of the age pattern

The common-shape model substantially underpredicted early births for the 1950s cohort when its fitted probabilities were averaged over observed covariates among those who had reached 20. This was especially clear at 18. An exploratory point fit with a separate age spline by cohort improved agreement. For a transparent check, fit this same specification using all 1,000 attempted resamples. Retain the shared knots, main education and covariate definitions, links, weights, interaction of cohort with schooling and the two orders of standardisation. The extra terms interact cohort with the four time-spline basis functions. Record discrepancies at all three ages, both cohorts and the resulting contrasts, whether or not they agree with the working-plan specification. The check is in-sample, was motivated by observed misfit and does not address limited overlap. The original model remains identifiable as the working-plan analysis.

## Warnings in the completed refits

Some otherwise successful refits raised warnings about potentially unbounded coefficients. Retain the successful fits for the original intervals. As a post hoc numerical check, repeat all core component intervals on the common set of complete draws without any warnings across the seven specifications. Compare endpoint changes in the original units. Evaluate whether the interval includes zero before and after the exclusion. The check concerns the fitted models only. It cannot resolve sparse support for the historical comparison.

## Post hoc assessment of precision in the direct estimates

The age-20 contrast between the South-West and North-West had a simultaneous lower limit close to zero in the first 1,000 draws. This prompted a 20,000-draw exploratory run and a separate 100,000-draw check. Neither set reuses the initial replicates. The second check excludes the pilot. Each run uses both complete families of comparisons, with 28 area changes and 60 zone-pair differences, so the original multiplicity adjustment is retained. The individual 1,000-draw sets describe numerical variability. The pooled result uses a fresh standard error for each contrast and a fresh critical value for each family.

The 100,000-draw check also recalculates the pointwise intervals for 103 reported entries in the direct comparisons, including repeated entries. It excludes historical model refits. All numerical displays retain their original analysis. The article reports the precision check separately in the text. The new code and seed schedules are documented in the [README](README.md) and implemented in [09_precision.R](R/09_precision.R).

Table 1 now describes the order of exclusions, Table 3 labels the two within-cell calculations by grouping order, and Table 6 clarifies the lower age bound in the directly observed restricted means. The label changes leave the numerical cells unchanged.

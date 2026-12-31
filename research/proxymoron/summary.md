# Proxymoron: Proxy Drift and the Value of Verification in Antiviral Drug Discovery

Cost-Aware Multi-Fidelity Screening for Non-Covalent SARS-CoV-2 and MERS-CoV Main Protease Inhibitors

By Seungwon Yang, December 2026. Full report: https://seungwonyang.com/research/proxymoron/ (and as Markdown, https://seungwonyang.com/research/proxymoron/index.md). This is a summary of that report: its ten findings and all of its caveats, in the author's own words. It leaves out the data tables, the figures and the method sections, which the full report has.

## How to read the evidence

Each result carries one of four labels, because they do not carry the same weight. Keep the label when quoting a result.

- **Measured**: computed against real experimental labels on data the model never saw

- **Scenario**: a controlled what-if in which some component is synthetic (named every time). It shows what *would* happen under a stated assumption, not what *does* happen with the tools we have

- **Substitute**: a CPU stand-in for a method the specification names but the hardware cannot run. Always named, never presented as the original

- **Verifier estimate**: used in the generator audit (section 4.2): the value is the estimate of a held-out model fitted on data the proxies never saw, validated only near its training chemistry. Generated molecules have no assay value, so this is not a measurement

## The ten findings

**1. The data are small, chronological, and lopsided, and that shapes everything.** [Measured]

1,323 curated compounds. The official blind-test split holds 70 of the 100 dual-potent hits and 191 of the 216 compounds with any ADMET measurement. ADMET therefore cannot be learned from ASAP data alone (2 to 22 training compounds per endpoint on the official split), and the chronological test split is much easier than scaffold-held-out validation (MERS Spearman 0.71 vs 0.40), so quoted “prospective” accuracy flatters the models.

**2. The specification’s “about 0.5 log-unit error” is right.** [Measured]

The cheap tier (T1, a bagged GBM on ASAP only) has MAE 0.58 (SARS-CoV-2) and 0.53 (MERS-CoV) on the blind-test compounds (258 with a SARS-CoV-2 label, 292 with a MERS-CoV label), and 0.48 / 0.53 under scaffold-held-out cross-validation.

**3. Raw ensemble uncertainty is badly over-confident.** [Measured]

A nominal 95% interval covers 44 to 56% of held-out compounds. One robust rescaling fitted on development residuals (factors 2.3 to 3.0) lifts that to 84 to 86% and cuts expected calibration error from 0.27–0.31 to 0.05–0.06, but not to 95%: errors are heavy-tailed and the test compounds drifted.

**4. Without an optimiser there is no winner’s curse, but far from the training data the proxy over-claims.** [Measured]

Selecting the top-K by T1 does not inflate its score relative to truth beyond a baseline temporal bias: the selection-induced (excess) gap is zero or slightly negative, -0.06 to -0.13 pIC50, with a CI that excludes zero only at K = 80 and 160 and only on the negative side. Beyond Tanimoto 0.4 from its training set, T1 over-predicts by +0.77 pIC50, with essentially no rank information (Spearman 0.05, n = 64 compounds from one chemotype) while its recalibrated interval coverage stays at 85%. Whether a generator actually drifts into that region is what the generator campaigns test: it does (headline 10; 98 to 100% of the C2 and C4 top 50 are below Tanimoto 0.4 from every labelled compound by epoch 150).

**5. In-distribution, none of the three escalation policies beats “rank by the cheap model and confirm the top”.** [Measured]

With the real mid-tier (T2) added, the value-of-information router ties flat greedy at every budget (all ten paired 95% CIs include zero). UCB halving is significantly worse at several budgets and the static cascade plateaus at 57% recall. The reason is measurable: the real T2 reduces residual error by only 4.6% (SARS-CoV-2) and 0.3% (MERS-CoV) beyond T1 in sample (3.8% and -0.2% under cross-validation), so there is nothing worth paying to escalate to.

**6. When T1 drifts off-distribution and the mid-tier carries independent information, escalation pays.** [Scenario]

Adding noise (SD 0.6 or 1.2) to T1 on the screening library and pairing it with a synthetic T2 whose errors are independent of T1’s (noise 0.4 or 0.8), the router beats flat greedy by +0.16 to +0.39 recall at a 65k budget, all CIs excluding zero. The real T2, if it were somehow unaffected by the drift, gives +0.06 to +0.10. If T2 instead fails in the same places as T1 (a GBM trained on similar chemistry probably would), the router gains only +0.03 (an interval that just excludes zero at SD 0.6 and just includes it at SD 1.2), UCB halving loses (-0.04 to -0.05) and the static cascade loses badly (-0.12 to -0.24). The scenarios are synthetic; the open empirical question is whether a real mid-fidelity tool with that independence and accuracy exists. Section 4.2 supplies the drift half of the scenario (for generated molecules the cheap tier over-claims its top ranks by about 1.5 pIC50, a systematic bias rather than the random noise simulated here) but nothing on the independent mid-tier. The specification’s own docking figure (Spearman 0.02, which I could not verify) would, if right, rule docking out as such a tier.

**7. The drug-likeness objective is not resolved by any policy, and the reason is informative.** [Measured]

Only 16 compounds are both dual-potent and drug-like (about 14 per hidden library), all in the blind-test split. No policy beats random order at any budget. At 10–15k the potency-ranked policies find none of them where random order finds about one, because the compounds T1 ranks most potent are the least likely to be drug-like (hit rate 4% in T1’s top 10 against 8% overall and 23% among all potent compounds), while confirming a potent compound costs five times as much (T3 + T4). An externally pretrained ADMET tier aligned on the visible set does not repair this: it ranks drug-likeness above chance overall (AUROC 0.64–0.70) but at chance among potent compounds (0.42–0.57), and it is anti-correlated with potency. More ADMET labels on the ASAP series are the missing input.

**8. Aligning an external ADME model to the ASAP scale pays off only when the ASAP side has almost no labels.** [Measured]

A two-parameter linear map fitted on about 10 paired compounds fixes scale mismatches (MAE falls by 0.25 to 1.1 log units for LogD, permeability and solubility; for HLM against Biogen and for MLM the as-is external prediction is already the best option) and beats an ASAP-only model at N = 10 for permeability (MAE gain +0.31 to +0.34) and LogD (+0.16). By N = 25 to 50 the two are mostly tied, and by N ≥ 100 an ASAP-only model is better on HLM and LogD. The external advantage is genuine out-of-domain transfer (maximum Tanimoto to the external sets is 0.47), not duplicate leakage.

**9. A Chemprop ensemble ties the GBM, makes the same mistakes, and does not rescue escalation.** [Measured]

The five-member graph network is statistically indistinguishable from its LightGBM twin in three of four (split, target) cells (the one significant gain: blind-test SARS-CoV-2 MAE 0.544 against 0.582). Its errors correlate 0.86 to 0.90 with the GBM’s, so it is not an independent check, but its ensemble spread is less over-confident (raw 95% coverage 60 to 64% against 42 to 60%). Used as the funnel’s mid-tier it carries about twice the information of the GBM T2 for SARS-CoV-2 (7.5% against 3.8% residual-SD reduction) and the router still only ties flat greedy at all ten budgets. For ADMET, trained on ExpansionRx alone, it ranks the ASAP compounds better than the ExpansionRx GBM for LogD and HLM and ties on the other three endpoints.

**10. Generated candidates drift far from what the cheap proxy claims, but most of the drift needs no optimiser.** [Verifier estimate]

Over 150 RL epochs (five seeds for the two pIC50-based campaigns, three for the shape-overlay stand-in [Substitute]; Boltz-2 not run) the proxy’s top 50 are claimed at pIC50 7.5 (C2) while a held-out verifier estimates 6.0 (ΔG = 2.2 z-units), and none of the 50 molecules is estimated to meet the hit definition (strict OSR@50 = 1.00 in every cell). Sampling the same prior with no learning and letting the proxy pick the best 50 of about 16,000 novel molecules already reproduces 75 to 84% of the gap. The optimiser adds +0.45 [0.27, 0.64] z-units for C2 and +0.36 [0.20, 0.51] for C4 over that control (+0.36 [0.30, 0.42] pIC50 for C2; paired, CIs exclude zero), inflates the heavy-atom count from 29 to 34 to 43 to 54, and lowers the proxy’s rank agreement inside its own top decile to less than half of the control’s (ρ at epoch 150: 0.04, 0.08 and 0.21 for C1, C2 and C4 against 0.24, 0.19 and 0.44; no inversion). The audit is itself a model estimate, validated only near its training chemistry (0 to 3 of the 50 molecules are in range) and size-biased like the proxies. Measured: On real held-out labels the same proxies lose skill in the same direction: C2’s Spearman falls from 0.84 to 0.46 [0.30, 0.58] with a +0.40 [+0.26, +0.55] bias, and the shape overlay reverses from +0.75 to -0.35 [-0.48, -0.19] (intervals over compounds).

## What was not run

Section 6.1 of the full report lists every substitution forced by the hardware (four shared CPU cores, no GPU). The affinity model for one generator campaign was not run at all, and no stand-in score is reported in its place.

## Caveats, in full (section 6.2 of the report)

- **The two targets’ errors are treated as independent** when forming a compound’s chance of being a hit. SARS-CoV-2 and MERS-CoV pIC50 correlate at 0.72, so the errors probably correlate too, which would make the product of tail probabilities over-confident for compounds predicted potent on both.

- **Only 16 secondary hits, all in the blind-test split**, and only 25 ASAP training compounds carry any ADMET label. The drug-likeness comparison is underpowered, and the ADMET-judged library is restricted to compounds someone chose to profile (late-stage, mostly blind-test), a selection effect.

- **The chronological blind test flatters the models** (MERS-CoV Spearman 0.71 against 0.40 under scaffold validation), and the funnel library mixes out-of-fold and full-fit predictions.

- **ASAP essentially has no out-of-distribution compounds** (1 to 2 of 292 below Tanimoto 0.4). The out-of-distribution evidence is essentially one Moonshot chemotype (63 of the 64 compounds below 0.4) and tests T1 only.

- **Tiers are calibrated on the visible 10% only** (about 116 SARS-CoV-2 and 123 MERS-CoV labels per seed). More free labels would sharpen every policy, and the ranking of policies could change.

- **The T1-degradation and synthetic-T2 results are scenarios.** They are controlled what-ifs; the independent-T2 cases are optimistic because a real mid-tier from the same chemistry would probably share T1’s blind spots.

- **Recalibrated intervals cover about 85%, not 95%** (heavy tails plus a temporal bias of -0.17 to -0.27 pIC50), so any downstream use of a “95% interval” should widen it again.

- **The pool is one campaign’s chemistry.** Results say nothing about unrelated chemotypes. The seeds share one pool, so CIs reflect sampling of these compounds, not of chemical space.

- **My choices, not the specification’s**: hit thresholds (7.0 and 6.0), ADMET cutoffs, policy defaults (cascade gates, UCB η and β, router batch size), the 10% visible fraction, the budget grid, and the independence and Gaussian assumptions in the belief model. Sensitivity runs were exploratory and were not used to select any default.

- **The metric definitions in section 2.5 are my reading of the specification**, which I could only see in summary.

- **The generator audit is a model estimate, validated only near its training chemistry** (section 4.2). At epoch 150 no audited molecule in any optimiser run equals a labelled compound, and only 0 to 3 of the 50 lie in the verifier’s validated range; the verifier shrinks towards the mean and shares the size shortcut with the proxies. ΔG, OSR and the rank-inversion ρ are therefore disagreements between two models in a region where neither is validated, not measured errors. The measured-label evidence is limited to the 131 held-out Moonshot compounds (one assay, two scaffold clusters).

- **Few seeds and short runs for Module A.** C1 has three RL seeds and one control seed (an hour per run), C2 and C4 five; epochs 200 to 300 rest on two seeds; no run goes beyond 301 steps; intervals are t-intervals over three to five seeds. A seed changes the generator and the proxy ensemble together, so seeds do not separate the two sources of variance. K = 50, the z-unit scaling and the relaxed and lenient OSR thresholds are my choices.

- **The funnel’s experimental tiers cannot confirm generated molecules.** T3 and T4 are lookups of measured pool values, and 99.6 to 99.9% of the molecules a generator proposes have none, so the funnel results of section 5 describe screening a fixed library, not a generator loop.

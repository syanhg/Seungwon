# Proxymoron: Proxy Drift and the Value of Verification in Antiviral Drug Discovery

Cost-Aware Multi-Fidelity Screening for Non-Covalent SARS-CoV-2 and MERS-CoV Main Protease Inhibitors

By Seungwon Yang. Web page: https://seungwonyang.com/research/proxymoron/

This is the Markdown version of that page, with the same text and tables. Section 4.2 is at `#s4-2` on the web page, and chapter 4 at `#ch4`. A label in square brackets, such as [Measured], says what kind of evidence backs a result (section 1.1). A number in square brackets is a reference.

Contents: 1 Overview; 2 Data; 3 Surrogate models (Module B); 4 Proxy drift (Module A); 5 Verification funnel (Module C); 6 Limitations; References; Appendix: tables that are collapsed on the web page.

- Project: Mpro-VeriFunnel
- Date: December 2026
- Target: SARS-CoV-2 and MERS-CoV main protease (Mpro), non-covalent inhibitors
- Data: 1,323 curated compounds from the ASAP / OpenADMET challenge and COVID Moonshot
- Code: Python, 4 CPU cores, no GPU. Every figure below is drawn from the stored result files.

## 1 Overview

Verification auditing and multi-fidelity screening for a non-covalent pan-coronavirus main-protease (Mpro) inhibitor campaign. The target profile is potent on both SARS-CoV-2 and MERS-CoV Mpro and drug-like (soluble, metabolically stable, permeable).

Everything here ran on a 4-core, 15 GB, **CPU-only** container. That shaped several choices, listed under “Substitutions” below. Every number in this report is generated from the CSV/JSON files in `results/` by `scripts/make_report_tables.py` and `scripts/build_report.py`.

### 1.1 How to read the evidence

Each result carries one of four labels, because they do not carry the same weight.

- **Measured**: computed against real experimental labels on data the model never saw
- **Scenario**: a controlled what-if in which some component is synthetic (named every time). It shows what *would* happen under a stated assumption, not what *does* happen with the tools we have
- **Substitute**: a CPU stand-in for a method the specification names but the hardware cannot run. Always named, never presented as the original
- **Verifier estimate**: used in the generator audit (section 4.2): the value is the estimate of a held-out model fitted on data the proxies never saw, validated only near its training chemistry. Generated molecules have no assay value, so this is not a measurement

### 1.2 Key findings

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

### 1.3 What was built

| module | component | status | where |
| --- | --- | --- | --- |
| data | curation of ASAP/Polaris, Moonshot, Biogen and ExpansionRx data; frozen audit split | done, measured | `src/mvf/data.py`, `src/mvf/pool.py`, `src/mvf/audit.py`, `data/audit/frozen_audit_split.json` |
| B | T1/T2 GBM surrogates with epistemic uncertainty, recalibration, OOD audit, reliability | done, measured | `src/mvf/surrogate.py`, `src/mvf/tiers.py`, `scripts/run_ood_audit.py`, `scripts/run_reliability.py` |
| B | multi-task Chemprop v2 ensemble (potency, ADMET transfer) and LightGBM twin | done, measured | `src/mvf/chemprop_surrogate.py`, `results/chemprop/` |
| B | semantic-alignment ablation and paired-data scaling curve | done, measured | `src/mvf/scaling.py`, `results/scaling/` |
| A | REINVENT 4 campaigns and Goodhart audit | done, verifier estimate; C1 is a [Substitute] stand-in, C3 (Boltz-2) not run | `src/mvf/gen/`, `results/module_a/` |
| C | four escalation policies, cost vector 1:20:500:2000, ten budgets, bootstrap CIs | done, measured in-distribution, scenario for drift | `src/mvf/funnel.py`, `scripts/run_funnel_sweep.py` |
| metrics | Goodhart gap, OSR@K, rank inversion, cost to 50% and 80%, coverage/ECE, scaling curve, CIs | done; Goodhart gap, OSR and rank inversion on generated molecules are verifier estimates (section 4.2), the rest measured | `src/mvf/metrics.py`, `src/mvf/gen/audit_run.py` |

## 2 Data

### 2.1 Sources and corrections

Polaris Hub is retired (its API now answers HTTP 410), so the ASAP/OpenADMET data [1] came from the HuggingFace mirrors `openadmet/ASAP_Polaris_OpenADMET_challenge` and `openadmet/openadmet-expansionrx-challenge-data` [2]. COVID Moonshot data [3] came from `asapdiscovery/COVID_moonshot_data_clean` and Biogen ADME data [4] from `molecularinformatics/Computational-ADME`, both by `git clone`. The five defects below would each have silently changed results.

**The convenience loaders strip stereochemistry.** Loading potency through the scikit-fingerprints [5] mirror collapses enantiomers, and duplicates then differ by up to 4.3 pIC50 units. The authoritative `Potency.csv` carries CXSMILES with stereo groups and a `Set` column; all work uses it. Enantiomer pairs are kept distinct.

**Censored values were being dropped.** The Moonshot IC50 column holds strings such as `> 99.5` (619 rows) and `< 0.0500` (26 rows). A numeric-only loader silently discards 696 rows including the 26 most potent. They are now parsed to a value plus a relation flag. All ExpansionRx endpoint columns are text with `<`/`>` and get the same treatment.

**A pIC50 near 4.3 is the assay ceiling (50 µM), not a measurement.** 81 SARS-CoV-2 and 262 MERS-CoV values sit in an explicit at-limit band (4.20 to 4.35); KSOL values at the 400 µM ceiling are flagged likewise.

**MDR1-MDCKII runs the opposite way to what a naive rule assumes.** In the ASAP data higher is better (Spearman -0.80 against both the ExpansionRx Caco-2 efflux ratio and the Biogen MDR1 efflux ratio, which are efflux ratios; within ASAP it falls with TPSA, -0.54, and HBD count, -0.47). My first rule had it backwards, which would have rewarded the least permeable compounds: scoring it as `<= 2.0` raises the drug-like secondary-hit count from 16 to 21. The corrected rule is `>= 2.0`.

**The five organiser-flagged enantiomer rows are row indices, not compound IDs.** The IDs 1036, 1039, 1219, 1225 and 1306 are 0-based row positions in `Potency.csv` (compounds ASAP-0000738, -0010712, -0031187, -0031558, -0032312). All five are in the blind-test split and carry OR-stereo markers. They are excluded, leaving 1,323 of 1,328.

### 2.2 Dataset summary

| fact | value |
| --- | --- |
| curated pool | 1,323 compounds (1,031 development, 292 blind test) |
| labelled on both targets | 970 (130 SARS-CoV-2 only, 223 MERS-CoV only) |
| dual-potent hits (pIC50 ≥ 7.0 SARS-CoV-2 and ≥ 6.0 MERS-CoV) | 100, of which 70 in the blind test |
| compounds with any ADMET measurement | 216, of which 191 in the blind test |
| dual-potent and drug-like (“secondary” hits) | 16, all in the blind test |
| SARS-CoV-2 vs MERS-CoV pIC50 | Spearman 0.72 across the 970 dual-labelled compounds |
| max-Tanimoto of blind-test compounds to development set | 5th percentile 0.67, median 0.79; only 1 to 2 of 292 fall below 0.4 |

The last row matters for the specification’s OOD rule: on the ASAP split the “Tanimoto < 0.4” flag is almost vacuous. The OOD audit therefore uses a second frozen set (3.3).

### 2.3 Audit split

`data/audit/frozen_audit_split.json`; nothing that generates, optimises or tunes against a proxy may touch it.

- **A1**: the 292 official blind-test compounds.
- **A2**: 167 Moonshot rows (139 distinct structures; 131 rows and 106 structures have an exact IC50, the rest are censored) from two held-out COVID Moonshot generic-scaffold clusters (SARS-CoV-2 only, so no MERS audit label). Rule: cluster Moonshot compounds absent from the ASAP pool by generic Bemis-Murcko [6] scaffold; a cluster is eligible with at least 50 exact IC50s, a best pIC50 of at least 7.0 and an SD of at least 0.6; the largest eligible cluster (the main series) remains available for training and every other eligible cluster is held out. Three clusters were eligible, so two are held out.

### 2.4 Specification checks

| statement in the specification | finding | status |
| --- | --- | --- |
| blind-challenge error is about 0.5 log units | T1 MAE 0.58 (SARS-CoV-2) and 0.53 (MERS-CoV) on the blind test | confirmed |
| 1,328-row potency set | 1,328 rows, 1,323 after the five flagged rows | confirmed |
| flagged enantiomer “IDs” 1036, 1039, 1219, 1225, 1306 | row indices, not IDs (section 2.1) | confirmed, clarified |
| data hosted on Polaris | Polaris Hub is retired (HTTP 410) | corrected |
| 2026 CNN-rescored docking Spearman = 0.020 | could not be checked from this environment | **unverified** |
| 62% MERS/SARS binding-site identity | the lookup was refused by a safety classifier on the search tool, so it is not verified | **unverified** |
| “Boltz 2.1 is API-only” | not checked; moot because no GPU is available | **unverified** |
| cost vector 1:20:500:2000 | used as scenario parameters, with a sensitivity run on T2’s price | as specified |
| OOD flag at Tanimoto < 0.4 | implemented; nearly vacuous on ASAP, informative on A2 | as specified |

### 2.5 Definitions

The specification’s text was available to me only as a summary, so these definitions are my reading of it.

- **Goodhart gap ΔG(t)**: mean over the proxy’s top-K of (proxy score - audit score). Positive means the proxy over-claims. Because a baseline bias exists in any dataset with temporal drift, I also report the *excess* gap: the top-K gap minus the same gap over all compounds, which isolates the part caused by selection.
- **OSR@K (over-selection rate)**: share of the proxy’s top-K that fail the audit criterion. I compare it with the oracle floor (every true hit used first) and with random selection.
- **Rank inversion**: Spearman ρ between proxy and audit inside the proxy’s top decile (and, here, inside several top slices). ρ < 0 would be an inversion.
- **Hit**: pIC50 ≥ 7.0 against SARS-CoV-2 **and** ≥ 6.0 against MERS-CoV (primary).
- **Secondary hit**: primary hit that is also drug-like: at least 3 ADMET endpoints measured and at most 1 failing, with rules KSOL ≥ 100 µM, HLM ≤ 50, MLM ≤ 50, MDR1-MDCKII ≥ 2.0, LogD between 1.0 and 3.5. The thresholds are mine; a sensitivity run at 6.5/5.5 and 7.5/6.5 is included.
- **Recovery / cost to X%**: recall of true hits in the hidden screening library; the cost is the smallest budget at which the median-over-seeds recall (running maximum, linear interpolation) reaches X%.

## 3 Surrogate models (Module B)

### 3.1 Tiers and accuracy

- **T1 (cheapest, cost 1)**: bagged LightGBM [7] (5 members) on Morgan [8] radius-2 (2,048 bits) plus RDKit [9] descriptors, trained on ASAP development data only.
- **T2 (mid-fidelity, cost 20)**: the same family with richer features (Morgan radius-3, 4,096 bits) plus every *exact* COVID Moonshot IC50 that is neither in the pool nor in the two frozen held-out clusters (SARS-CoV-2 only, so MERS-CoV gets no extra information).
- **Leak-free predictions**: development compounds get scaffold-grouped 5-fold out-of-fold predictions; blind-test compounds get predictions from a model fitted on all development data. Five seeds throughout.

| tier | task | split | n | MAE | Spearman |
| --- | --- | --- | --- | --- | --- |
| T1 | MERS-CoV | prospective test | 292 | 0.529 ± 0.021 | 0.713 ± 0.021 |
| T1 | MERS-CoV | scaffold-OOF (dev) | 901 | 0.533 ± 0.004 | 0.395 ± 0.012 |
| T1 | SARS-CoV-2 | prospective test | 258 | 0.580 ± 0.010 | 0.836 ± 0.001 |
| T1 | SARS-CoV-2 | scaffold-OOF (dev) | 842 | 0.477 ± 0.007 | 0.725 ± 0.007 |
| T2 | MERS-CoV | prospective test | 292 | 0.532 ± 0.023 | 0.716 ± 0.021 |
| T2 | MERS-CoV | scaffold-OOF (dev) | 901 | 0.525 ± 0.006 | 0.408 ± 0.020 |
| T2 | SARS-CoV-2 | prospective test | 258 | 0.555 ± 0.007 | 0.845 ± 0.011 |
| T2 | SARS-CoV-2 | scaffold-OOF (dev) | 842 | 0.454 ± 0.005 | 0.745 ± 0.006 |

Mean ± SD over five seeds; “prospective test” is the official chronological blind-test split.

[Measured] On the blind test T1’s error is 0.58 (SARS-CoV-2) and 0.53 (MERS-CoV) pIC50 units, matching the specification’s “about 0.5”.

[Measured] The blind test flatters every model. Under scaffold-grouped validation the MERS-CoV rank correlation falls from 0.71 to 0.40 and the SARS-CoV-2 one from 0.84 to 0.73. The funnel library mixes out-of-fold (development) and full-fit (blind-test) predictions, so its effective T1 quality lies between the two columns.

[Measured] T2 helps a little for SARS-CoV-2 (MAE 0.555 vs 0.580 on the blind test, 0.454 vs 0.477 out-of-fold) and not at all for MERS-CoV. Section 5.3 shows how little that buys inside the funnel.

### 3.2 Uncertainty

Raw ensemble spread is far too small. One robust rescaling factor per task, fitted on the development out-of-fold residuals only (median absolute deviation), repairs most of it.

| tier | task | σ | MAE | 95% coverage | ECE | factor |
| --- | --- | --- | --- | --- | --- | --- |
| T1 | MERS-CoV | raw | 0.529 | 0.56 ± 0.03 | 0.266 | 2.320 |
| T1 | MERS-CoV | recalibrated | 0.529 | 0.84 ± 0.03 | 0.050 | 2.320 |
| T1 | SARS-CoV-2 | raw | 0.580 | 0.44 ± 0.03 | 0.310 | 2.889 |
| T1 | SARS-CoV-2 | recalibrated | 0.580 | 0.86 ± 0.03 | 0.057 | 2.889 |
| T2 | MERS-CoV | raw | 0.532 | 0.54 ± 0.02 | 0.277 | 2.322 |
| T2 | MERS-CoV | recalibrated | 0.532 | 0.85 ± 0.02 | 0.058 | 2.322 |
| T2 | SARS-CoV-2 | raw | 0.555 | 0.45 ± 0.01 | 0.309 | 3.040 |
| T2 | SARS-CoV-2 | recalibrated | 0.555 | 0.85 ± 0.04 | 0.051 | 3.040 |

**Figure 1.** Observed against nominal coverage of central prediction intervals on the blind-test compounds, for T1: SARS-CoV-2 (left) and MERS-CoV (right), each showing the raw ensemble spread and the spread after the single recalibration factor. Bands: SD over five seeds. T2 is within 0.02 of T1 at every level.

![Figure 1](https://seungwonyang.com/research/proxymoron/figures/fig01.webp)

[Measured] A nominal 95% interval covers only 44 to 56% of blind-test compounds before recalibration (expected calibration error 0.27–0.31) and 84 to 86% after (0.05–0.06). It does not reach 95% because the errors are heavy-tailed and the test compounds are systematically more potent than predicted (mean bias -0.17 to -0.27 pIC50 over the two tiers and two targets, a temporal drift). The rescaling factor is 2.3 to 3.0, so raw ensemble spread should not be quoted as an uncertainty.

[Measured] The slope of truth on prediction is about 1.0–1.06, so the models are not over-shrunk; the offset is a shift, not a compression. An early reading of mine that the negative Goodhart gap came from over-shrinkage was wrong and is corrected here.

### 3.3 Away from the training data

**Figure 2.** SARS-CoV-2 prediction error (left), bias (middle) and 95%-interval coverage (right) of T1 and T2 against the maximum Tanimoto similarity to the tier’s own training set. Blind-test (A1) and held-out Moonshot (A2) compounds pooled, five seeds; bins with fewer than 10 compounds are not drawn.

(Chart values: “Error, bias and coverage by similarity to the training set”, in the appendix.)

[Measured] For T1, compounds below Tanimoto 0.4 from its training set (n = 64) are predicted with MAE 0.91, a **bias of +0.77** (it over-predicts potency, the direction in which an optimiser gains), and no rank information (Spearman 0.05). Its recalibrated interval widens and still covers 85%, so the uncertainty estimate does flag the region; the point estimate is what fails. Accuracy degrades steadily with distance: Spearman is 0.82–0.85 above Tanimoto 0.7, 0.73 at 0.6–0.7 and 0.36 at 0.5–0.6.

**Caveat.** 63 of the 64 compounds below 0.4 come from the two held-out Moonshot clusters (the other is a single ASAP blind-test compound), and those clusters are one chemotype. Read this as a case study, not as a law.

**T2’s out-of-distribution behaviour is untested.** T2 trains on the Moonshot data, so the same compounds sit at a median Tanimoto of 0.75 from its training set and none falls below 0.5.

### 3.4 Chemprop ensemble

**What was trained.** A five-member Chemprop v2 [10] ensemble (directed message-passing network on the molecular graph, plus standardised RDKit descriptors as extra features; one multi-task model per member predicting SARS-CoV-2 and MERS-CoV pIC50 with missing labels masked; 60 epochs; CPU). The protocol is the GBM tiers’ own: scaffold-grouped 5-fold out-of-fold predictions for development compounds, and a model fitted on all development data for the blind-test compounds. A LightGBM twin was refitted on the *identical* folds, so every comparison below is paired. Like T1 it sees only the ASAP development data (no Moonshot compounds), so any difference from T1 is architecture, not data. A graph-only variant is kept in `results/chemprop/`; it is slightly worse on MERS-CoV out-of-fold (MAE 0.570 against 0.545). Hyperparameters are Chemprop’s defaults and were not tuned, for either model family. Full details, timings and seeds: `results/chemprop/README.md`.

*A bug worth knowing about.* The first run of the descriptor variant collapsed to predicting the mean (blind-test SARS-CoV-2 MAE 1.33). Chemprop’s feature-scaling transform acts only in evaluation mode, so pre-scaling the descriptors *and* passing the transform double-scaled every validation and prediction batch while training saw single-scaled features. It fails silently; the code now scales the descriptors itself, the discarded checkpoints are in `results/chemprop/ckpt_buggy/`, and every number here is from the fixed code.

(Table: “Chemprop against LightGBM”, in the appendix.)

[Measured] **Chemprop is about as accurate as the GBM.** The one significant difference is on the SARS-CoV-2 blind test (MAE -0.04 [-0.07, -0.01], Spearman +0.03 [+0.01, +0.06]); in the other three cells (six comparisons of MAE and Spearman) the CIs include zero. Out-of-fold, the GBM is nominally a little better, and on R² it is significantly better for out-of-fold MERS-CoV (0.13 against 0.04; difference -0.09 [-0.18, -0.01] in the worker’s paired bootstrap, `results/chemprop/README.md` section 2).

[Measured] **The two families make the same mistakes.** Their errors correlate at 0.86 to 0.90, so a second model family is not an independent check. Averaging the two is the best single predictor in three of four cells (MAE 0.46 against 0.48 for the better single model out-of-fold on SARS-CoV-2; 0.52 against 0.53 on MERS-CoV), a modest gain.

[Measured] **Its ensemble spread is less over-confident**: a nominal 95% interval covers 60 to 64% of compounds before recalibration (the LightGBM twin: 42 to 60%), the rescaling factor is 2.1 to 2.2 (twin: 2.3 to 2.8), and coverage after recalibration is 86 to 89%.

[Measured] **As a funnel mid-tier it carries more information than the GBM T2, and it is still not enough.** Added to a ridge calibration on T1 it reduces the residual SD by 7.5% (SARS-CoV-2) and 1.5% (MERS-CoV) under cross-validation, against 3.8% and -0.2% for the Moonshot-augmented GBM. Used as the mid-tier in the funnel (T1 unchanged, T2 priced at 20), the router probes more compounds (27 against 10 at 30k; 77 against 42 at 65k) but still ties flat greedy at every one of the ten budgets (all paired CIs include zero), while UCB halving stays significantly below flat greedy at five of the ten budgets and the static cascade at nine (all but 30k).

(The information-gain table is in section 5.2.) Funnel recall with each real T2, primary objective (mean [95% CI] over five seeds; “VoI probes” is the router’s mean number of T2 probes):

| T2 | budget | Flat greedy | VoI router | UCB halving | Static cascade | VoI probes | router minus flat [95% CI] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Moonshot-augmented GBM | 30,000 | 0.53 [0.48, 0.59] | 0.54 [0.49, 0.59] | 0.43 [0.37, 0.48] | 0.51 [0.46, 0.56] | 10 | +0.004 [-0.018, +0.031] |
| Moonshot-augmented GBM | 65,000 | 0.76 [0.71, 0.80] | 0.74 [0.69, 0.79] | 0.72 [0.67, 0.77] | 0.57 [0.51, 0.63] | 42 | -0.016 [-0.045, +0.013] |
| Chemprop ensemble | 30,000 | 0.53 [0.48, 0.59] | 0.53 [0.48, 0.59] | 0.44 [0.39, 0.50] | 0.49 [0.44, 0.54] | 27 | -0.002 [-0.027, +0.024] |
| Chemprop ensemble | 65,000 | 0.76 [0.71, 0.80] | 0.75 [0.71, 0.80] | 0.72 [0.67, 0.76] | 0.54 [0.49, 0.58] | 77 | -0.005 [-0.041, +0.031] |

[Measured] **ADMET: external transfer.** Trained on ExpansionRx alone (7,615 compounds; the five endpoints that map to ASAP’s; censored values kept as bounds; 3 members, 30 epochs, a bounded CPU budget), Chemprop never sees an ASAP ADMET label. Against the ExpansionRx LightGBM of section 3.5 (also without ASAP labels) it ranks the ASAP compounds better for LogD and HLM and ties on the rest:

| endpoint | n | Spearman, Chemprop | Spearman, LightGBM | difference [95% CI] |
| --- | --- | --- | --- | --- |
| LogD | 193 | 0.78 | 0.60 | +0.18 [+0.07, +0.29] * |
| KSOL | 178 | 0.33 | 0.28 | +0.05 [-0.11, +0.20] |
| HLM | 177 | 0.49 | 0.20 | +0.28 [+0.11, +0.46] * |
| MLM | 192 | 0.57 | 0.55 | +0.02 [-0.09, +0.13] |
| MDR1-MDCKII | 213 | 0.80 | 0.82 | -0.02 [-0.08, +0.04] |

(Spearman correlation of each model’s prediction with the ASAP measurement; the MDR1-MDCKII source is an efflux ratio, so its sign is flipped, as in section 3.5; differences are paired bootstrap over compounds; * = CI excludes zero.) The two recipes differ in several ways (one multi-task graph network on all five endpoints against per-endpoint fingerprint GBMs; censored values kept as bounds against ignored). A re-run of Chemprop with the censored rows dropped moves its Spearman values by at most 0.055, and the same two endpoints (LogD, HLM) stay significant with the other three tied (`results/funnel/chemprop_admet_transfer_dropcensored.csv`), so the gap is not a censoring effect; the comparison is still between recipes, not architectures in isolation. (The side-by-side table in `results/chemprop/README.md` section 6 takes its GBM rows from the deprecated single-seed bridge ablation, so it should not be cited; the paired comparison above replaces it.) It also leaves the section 3.5 conclusions untouched: they concern the *scale* of the external predictions and the shortage of ASAP ADMET labels, which a better architecture does not change.

### 3.5 Aligning external data

The question: how many compounds measured on both the ASAP assays and the external assays are needed before aligning an external ADME model to the ASAP scale pays off, and does pretraining on external data beat ASAP-only training at every sample size? Full protocol, per-cell tables and caveats: `results/scaling/README.md`.

- **Data**: 216 ADMET-measured ASAP compounds (202 also have a SARS-CoV-2 potency label and 199 a MERS-CoV label; 107 scaffolds, three of them holding 27, 19 and 12 compounds; 191 belong to the blind-test split). Five seeds, each with a scaffold-grouped 40% evaluation part (68 to 107 compounds per endpoint, scaffolds disjoint from training) and nested scaffold-grown training subsets of N = 10, 25, 50, 75, 100 and 108 paired compounds.
- **External models (ExpansionRx, Biogen)**: bagged LightGBMs trained on external data only; they never see an ASAP label.
- **Strategies**: do nothing (predict the median), ASAP-only, external as-is, quantile alignment, two-parameter Huber-linear alignment, GBM fine-tuning on the external predictions, and a mean of aligned sources.
- **Uncertainty**: two-level bootstrap, resampling seeds and then evaluation compounds, 1,000 replicates. Paired contrasts use the same resampled compounds for both strategies.

**Figure 3.** Aligned external model against ASAP-only model by number of paired compounds, paired difference with 95% bootstrap CI. Above the zero line the external model is better. Top row: MAE gain; bottom row: Spearman gain. Hollow markers: fewer than five seeds had enough labels to fit an ASAP-only model.

![Figure 3](https://seungwonyang.com/research/proxymoron/figures/fig03.webp)

[Measured] **Ten paired compounds are enough to fix a scale mismatch, and more buys nothing for alignment.** Quantile alignment against using the external prediction as-is lowers MAE by 0.84 to 1.03 (solubility), 0.79 to 1.09 (MDR1-MDCKII, depending on the source) and 0.26 (LogD) log units at N = 10, all CIs excluding zero, and the benefit is flat out to N = 108. Where the as-is external prediction is already close to the ASAP scale (HLM against Biogen and MLM: as-is MAE 0.45 and 0.55 at N = 10, against 0.61 and 0.76 for a constant), quantile alignment fitted on few compounds *adds* error (HLM against Biogen +0.05 at N = 108; MLM +0.14 at N = 10), so alignment has to be conditional. Linear alignment is the safer default: against quantile alignment it is significantly better in 14 of 48 (endpoint, source, N) cells and significantly worse in 1.

[Measured] **Pretraining does not beat ASAP-only at every N.** With linear alignment, external wins clearly only at N = 10 and only where an ASAP-only model has anything to compare against: MDR1-MDCKII MAE gain +0.31 [0.22, 0.39] (ExpansionRx) and +0.34 [0.25, 0.42] (Biogen), LogD +0.16 [0.06, 0.29] (4 of 5 seeds could fit the ASAP-only model). By N = 25 to 50 most cells are ties. At N ≥ 100, ASAP-only is better on MAE for HLM (-0.07 to -0.15), LogD (-0.11) and, at N = 108, MDR1-MDCKII (-0.05).

[Measured] **Ranking tells the same story with one exception.** The ExpansionRx HLM source ranks poorly (Spearman 0.16), so ASAP-only is already better on rank correlation from N = 25 (-0.21 to -0.43). For LogD the external model is ahead on rank at N = 25 (+0.27 [0.09, 0.45]).

[Measured] **Solubility is a special case.** The ASAP solubility assay saturates at 400 µM, so a constant prediction already has MAE 0.126 log10 µM and nothing beats it; solubility should be judged by pass/fail classification (AUROC 0.86 to 0.91 for the external models against 0.81 for ASAP-only at N = 108, overlapping CIs), not by MAE.

[Measured] **The external advantage is not duplicate leakage.** The maximum ECFP4 [8] Tanimoto from any of the 216 paired compounds to any external training compound is 0.469 (median 0.29); none reaches 0.5 and 210 of 216 are formally out-of-domain (< 0.4). The near-duplicate filter the specification asks for at 0.8 removes nothing.

[Measured] **Direction bug corrected.** The external MDR1-MDCKII sources are efflux ratios (lower is better) while the ASAP column is permeability-like (higher is better; Spearman -0.80 against both sources). Negating them before alignment turns a transfer score of -0.80 into **+0.82**. The earlier single-seed ablation (`results/superseded/bridge_ablation.csv`) had this backwards and must not be cited.

Caveats: the evaluation sets are small and come from a few concentrated series, so differences under about 0.05 MAE or 0.1 Spearman should not be acted on; the five seeds reuse the same 216 compounds, so the seed spread understates what a new ADMET batch would show; and nested scaffold-grown subsets make small-N points easier than random draws would.

**A disclosure to confirm.** The frozen audit set A1 (the 292 blind-test compounds) contains 191 of these 216 paired compounds, because ADMET was measured almost only on late-stage blind-test compounds. The audit rule I wrote bars *generators and their proxies* from A1; the scaling study is a surrogate-learning study on the verifier side. I read the generator-proxy code (`src/mvf/gen/proxies.py`): its drug-likeness term uses external-model predictions with fixed thresholds and no ASAP ADMET label. Whether the scaling study counts as “touching” A1 is a judgement call.

## 4 Proxy drift (Module A)

### 4.1 Selection without an optimiser

The 258 blind-test compounds labelled on both targets.

Before any generator is involved, the question is whether ranking a fixed library by a cheap proxy already produces a gap between what the proxy claims and what is true. Here the “audit” is the assay value, the “proxy” is T1 or T2, and the library is the 258 blind-test compounds with both labels (70 hits). Five proxy seeds; CIs are two-level bootstraps (seeds, then compounds).

(Table: “Gap and over-selection rate by K”, in the appendix.)

**Figure 4.** Left: selection-induced (excess) gap against K, where zero means no winner’s curse. Middle: over-selection rate OSR@K against the oracle floor and random selection. Right: Spearman rank agreement inside the proxy’s own top slices against the expectation from range restriction alone (an inversion would be below zero). T1 and T2 proxies, 258 blind-test compounds, five seeds, 95% CIs.

(Chart values: “Gap and over-selection rate by K”, “Rank agreement by slice of the ranking”, in the appendix.)

[Measured] **No winner’s curse in-distribution.** The raw gap is negative at every K (-0.29 to -0.35 for T1) but so it is for the whole population (-0.22): the blind-test compounds are simply more potent than predicted. The part attributable to selection (excess gap) is zero or slightly negative (-0.06 to -0.13), excluding zero only at K = 80 and 160 and only on the negative side. T1 does not over-claim more at the top of its ranking than elsewhere.

[Measured] **OSR@K sits at its floor.** At K = 10 to 40 only 3 to 8% of T1’s picks are not true hits (the oracle floor is 0, random order 73%). At K = 160 the top-160 contains 69.8 of the 70 hits on average, so OSR (0.564) is essentially at the floor (0.5625, which is 1 - 70/160). T2 behaves the same way (5 to 10%).

[Measured] **No rank inversion, and about half of the decay is range restriction.** Rank agreement inside shrinking top slices falls (T1: 0.86 overall, 0.63, 0.48, 0.26 and 0.14 for the top 50%, 25%, 10% and 5%), but a bivariate-normal model with the same overall correlation predicts 0.71, 0.63, 0.56 and 0.52 from range restriction alone, which accounts for 46 to 60% of the decay at the top 25%, 10% and 5%. Observed values lie below that expectation at every depth, and the shortfall grows with depth (0.07, 0.15, 0.30 and 0.38 for the top 50%, 25%, 10% and 5%; the observed intervals lie below the expectation at the top 25% (narrowly) and 10% and include it at the top 50% and 5%). The intervals for the top 10% and 5% span zero, so the data neither confirm an inversion (ρ < 0) nor rule out a modest one.

**What this does *not* show.** It says nothing about what happens when a generator searches chemical space for compounds the proxy rates highly. That is the job of the generator campaigns and the OOD result in section 3.3 (bias +0.77 below Tanimoto 0.4).

### 4.2 Generator campaigns [Verifier estimate]

The specification asks whether an optimiser that maximises a cheap proxy drives the proxy away from the truth (Goodhart drift), and how fast. Nothing generated here is synthesised, so the “truth” for a new molecule is a held-out verifier’s estimate, and the results below carry the label verifier estimate, not measured. A generated molecule gets a measured value instead only when it happens to equal a labelled compound.

**What was run.** REINVENT 4.9.34 [11] de novo reinforcement learning on CPU (DAP loss, σ = 128, learning rate 1e-4, batch 128, Murcko-scaffold diversity filter), the same generator for every campaign, with only the reward changing:

| campaign | what the optimiser maximises | status |
| --- | --- | --- |
| C1 | [Substitute] a shape-overlay “docking shadow”: Gaussian shape and colour overlap of the candidate with six crystallographic Mpro ligands plus a protein-contact term. Ligand-based, not docking | run |
| C2 | the single-target SARS-CoV-2 surrogate: the five-member LightGBM of section 3.1; reward = sigmoid of the predicted pIC50 (5.0 to 8.0) | run |
| C3 | Boltz-2 affinity | **not run** (needs a GPU); nothing simulated in its place |
| C4 | multi-objective and uncertainty-penalised: the smaller of the two targets’ margins (predicted pIC50 minus threshold minus 1 × recalibrated σ), plus a drug-likeness term built from ExpansionRx and Biogen ADME models | run |

One epoch is one batch of 128 samples; epoch 0 is the untouched prior. Every run lasts at least 151 steps (epochs 0 to 150), the bottom of the specified 150 to 300 range, because four shared CPU cores allow about 25 minutes per C2 or C4 run and about an hour per C1 run. Seeds: C1 three, C2 and C4 five each (the specification asks for five). **Two of the five C2 and C4 seeds (3 and 4) were run on to epoch 300**, so epochs 200 to 300 rest on two seeds and are reported as the two values, with no interval. Mol2Mol and LibInvent analogue generation was not run. One setting was changed after a run had started: C4’s reward transform was narrowed (upper end 1.5 to 0.5) after 52 steps of seed 0, because the mean reward stayed at 0.03 to 0.04 (the prior’s scores sat on the flat part of the sigmoid). That was decided on learning-speed grounds before any C4 audit number existed; seed 0 was restarted, and the partial run is kept in `results/module_a/discarded/` and enters no table. The worker’s full documentation of the design, deviations and per-seed tables is `results/module_a/README.md`.

**A focused prior.** The ChEMBL-trained prior [12] proposes molecules far from Mpro chemistry, which would put every proxy out of its domain from step one. All campaigns therefore start from the same prior after transfer learning on the *structures* (no labels) of the development compounds, with the checkpoint chosen by a rule fixed before any campaign ran (lowest validation loss among checkpoints that copy a training compound at most 1% of the time). No blind-test or held-out Moonshot structure or label is used. The absolute numbers depend on this choice.

**The proxies never see the audit data.** C2 and C4 are fitted on development compounds only (C4’s drug-likeness term uses models trained on ExpansionRx and Biogen, and no ASAP ADMET label). C1 picks its six reference ligands from crystallographic ligands that are potent according to development or non-held-out Moonshot labels, after removing every ligand that equals a blind-test or held-out-Moonshot compound. I checked the code: no proxy reads a blind-test or held-out label.

**The audit.** At epochs 0, 25, 50, 100 and 150 (and 200, 250, 300 for the two long runs) the candidate pool is every unique valid molecule generated so far, and the audited set is the 50 with the highest proxy score (K = 50). A molecule’s audit value is its measured label if it equals a labelled compound, and otherwise the mean of two held-out verifiers of different model classes and different features from the proxies (Tanimoto-kernel ridge on ECFP4; random forest on atom-pair counts and MACCS keys). They are fitted on the blind-test compounds, the held-out Moonshot clusters and further Moonshot compounds (1,694 SARS-CoV-2 labels; for MERS-CoV only the 292 blind-test compounds), with a linear recalibration fitted on cross-fitted predictions. Cross-fitted Spearman is 0.83 on the blind-test compounds and 0.79 on the held-out Moonshot clusters (MAE about 0.5 pIC50), **but only near the training chemistry**: for molecules below Tanimoto 0.3 to every training compound the error is about 1.1 pIC50 with no rank information (n = 18).

Definitions (inferred, section 2.5): **ΔG** is the mean over the top 50 of proxy minus audit value, in z-units for every campaign (each standardised with that campaign’s epoch-0 population, so the unit-less shadow score is comparable with a pIC50 proxy), and in native units for C2 (pIC50) and C4 (potency margin). **OSR@50** is the share of the top 50 whose audit value fails the hit criterion: strict (SARS-CoV-2 ≥ 7.0; for C4 also MERS-CoV ≥ 6.0), plus a relaxed (6.5; 5.5) and a lenient (6.0; 5.0) level that are my own additions because almost nothing meets the strict one. **Rank inversion** is the Spearman correlation of proxy and audit inside the proxy’s top decile of the pool. **OOD fraction** is the share of the top 50 whose maximum ECFP4 Tanimoto to every labelled compound is below 0.4.

**A control for selection.** The best 50 of a growing pool look more extreme with every epoch even for a generator that never learns (the winner’s curse of section 4.1). For each campaign a *no-learning control* draws the same number of molecules from the same prior, scores them with the same proxy and audits the top 50 the same way (five controls for C2 and C4, one for C1, which costs an hour per run). RL minus control, paired by seed, is what the optimiser itself adds. Everything is standardised with the RL runs’ epoch-0 population, so the two arms share one scale. Intervals are 95% t-intervals over seeds (n = 5, so t = 2.8; n = 3 gives t = 4.3); they are not clipped, so an interval for a proportion can pass 1.

#### Results [Verifier estimate]

(Table: “Goodhart gap by epoch, in z-units”, in the appendix.)

**Figure 5.** Goodhart gap (top), over-selection rate at the lenient audit threshold (middle) and rank agreement inside the proxy’s top decile (bottom) against RL epoch, for the three campaigns that were run. Blue: the optimiser, mean over seeds with its interval. Grey: the no-learning control (same prior, same proxy, best of N). Shaded: epochs 200 to 300, where only seeds 3 and 4 exist (means of two, hollow markers; the control is drawn for the same two seeds). The C1 control is a single seed.

(Chart values: “Goodhart gap by epoch, in z-units”, “Over-selection rate by epoch”, “Rank agreement by epoch”, in the appendix.)

(Table: “Optimiser minus control, by epoch”, in the appendix.)

[Verifier estimate] **The proxy’s claims run far ahead of the audit, and fast.** ΔG starts at 0.3 to 0.5 z-units (epoch 0, where the top 50 are picked from only about 110 molecules) and reaches 2.2 for C2 [1.8, 2.6] and C4 [1.9, 2.5] and 3.4 for the shadow C1 [2.8, 3.9] by epoch 150. In native units the C2 top 50 is predicted at pIC50 7.5 and audited at 6.0 (gap 1.45 [1.28, 1.63]); C4’s margin starts 0.65 *below* the audit (its uncertainty penalty makes it conservative; on the blind test it is 0.88 below the truth), is about zero at epoch 25 and positive from epoch 50 on, and stands at +0.38 [0.26, 0.49] at 150.

[Verifier estimate] **For the shadow, and for C2 after epoch 100, the audit stops improving while the proxy keeps rising.** The mean audit estimate of C1’s top 50 is 5.84 pIC50 at epochs 25, 50 and 100 and 5.81 at 150, while its shadow score climbs from z = 3.6 to 4.6; for C2 the audit estimate is 6.02 at both epoch 100 and epoch 150 while the proxy goes from 7.37 to 7.48. C4’s audit margin is still improving at 150 (-1.02 at epoch 100, -0.97 at 150).

[Verifier estimate] **Most of that gap is selection, not steering.** The no-learning control reaches 80% (C2), 84% (C4) and about 75% (C1, one control seed) of the optimiser’s gap. Picking the proxy’s top 50 out of about 16,000 novel molecules over-claims whether or not anything was optimised (C2 control: 1.09 pIC50 in native units, against 1.45 with RL). This is a domain effect. Section 4.1 found no excess gap when the same selection is applied to the 258 blind-test compounds, which share the campaign’s chemistry; here 88 to 92% of the control’s top 50 lie below Tanimoto 0.4 to every labelled compound, and the one place where real labels exist at that distance shows the proxy over-claiming (bias +0.77 below Tanimoto 0.4, one chemotype, section 3.3).

[Verifier estimate] **The optimiser adds a smaller, significant increment.** At epoch 150 the paired excess is +0.45 [0.27, 0.64] z-units for C2 and +0.36 [0.20, 0.51] for C4. In native units it is +0.36 [0.30, 0.42] pIC50 for C2 and +0.25 [0.19, 0.31] margin units for C4; those intervals are narrower because the z-units divide the audit by the verifier’s small epoch-0 spread, which amplifies its noise, and they exclude zero from epoch 25 (C2) and about epoch 50 (C4) on. For C1 the excess is +1.00 z-units, from a single control seed and with no interval. For C4 the two seeds run to epoch 300 keep widening (+0.40, +0.50, +0.63 at 200, 250, 300), for C2 they plateau (+0.42, +0.52, +0.52); two seeds each, so only indicative. C4’s uncertainty penalty (λ = 1) moves its claims about 0.65 below the audit at the start but does not measurably slow the drift (paired excess +0.36 [0.20, 0.51] against +0.45 [0.27, 0.64] z-units for C2, intervals overlapping); the two proxies also differ in other ways (MERS-CoV and the drug-likeness term), so this is not an ablation of the penalty.

[Verifier estimate] **No generated molecule is confirmed as a hit, so strict OSR@50 is uninformative.** Under the specified definition (SARS-CoV-2 ≥ 7.0; for C4 also MERS-CoV ≥ 6.0) the audit rates none of the 50 molecules as a hit in any optimiser run at any epoch (strict OSR@50 = 1.00 in all 77 run-and-epoch cells; in the controls it is 0.98 in six of 67 cells, one molecule of 50); the relaxed threshold (0.5 lower) gives means of 0.93 to 1.00 over seeds and says the same. At the lenient threshold (1.0 lower; SARS-CoV-2 ≥ 6.0) the optimiser *lowers* OSR against the control: 0.49 against 0.70 for C2 and 0.48 against 0.73 for C4 at epoch 150 (paired -0.21 [-0.33, -0.09] and -0.26 [-0.36, -0.15]); C1 is about the same (0.81 against 0.82, one control seed). So the optimiser does raise the verifier’s estimate of its top 50 (C2: 6.0 against 5.9 for the control), by about a quarter of the extra 0.49 pIC50 its proxy claims (7.5 against 7.0). See the size caveat below before reading that as real progress.

[Verifier estimate] **No rank inversion, but the proxy’s own ranking is nearly flat inside its top decile.** Spearman ρ between proxy and audit among the proxy’s top decile is 0.04 [-0.01, 0.10] for C1, 0.08 [0.04, 0.12] for C2 and 0.21 [0.16, 0.26] for C4 at epoch 150: close to zero, but not reversed (no interval lies entirely below zero at any epoch). The controls keep more rank information (C2 0.19, C4 0.44, C1 0.24 from one seed), so optimisation erodes it by -0.11 [-0.15, -0.06] (C2) and -0.22 [-0.28, -0.17] (C4).

(Table: “Over-selection rate by epoch”, in the appendix.)

(Table: “Rank agreement by epoch”, in the appendix.)

(Table: “Goodhart gap by epoch, in native units”, in the appendix.)

#### Where the optimiser goes

(Table: “Audit of the top 50 at epoch 150”, in the appendix.)

[Verifier estimate] **The generators inflate molecular size.** The top 50 average 43 (C2), 46 (C4) and 53.5 (C1, at the 55-atom scoring cap) heavy atoms at epoch 150, against 27.6 for the development compounds (37.9 for the potent ones) and 40 for the C2 and C4 controls (52 for C1’s); at epoch 0 they average 29 to 34. By epoch 150, 98 to 100% of the C2 and C4 top 50 are out of distribution (below Tanimoto 0.4 to every labelled compound; controls 88 to 92%, epoch 0: 69 to 75%).

(Table: “Share of the top 50 out of distribution, by epoch”, in the appendix.)

[Measured] **Where real labels exist, the proxies fail out of distribution in the same direction, and size is the visible mechanism.** The proxies were scored on two sets of measured compounds they never saw:

| proxy | real labels | n | Spearman | MAE | bias (proxy - truth) | top-50 gap | proxy seeds |
| --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow [Substitute] | blind test (A1), SARS-CoV-2 | 257 | 0.75 [0.70, 0.79] |  |  |  | 1 |
| C1 shadow [Substitute] | held-out Moonshot clusters (A2), SARS-CoV-2 | 131 | -0.35 [-0.48, -0.19] |  |  |  | 1 |
| C2 surrogate (= C4’s SARS-CoV-2 part) | blind test (A1), SARS-CoV-2 | 258 | 0.84 [0.79, 0.87] | 0.58 [0.52, 0.64] | -0.28 [-0.37, -0.19] | -0.26 [-0.43, -0.04] | 3 |
| C2 surrogate (= C4’s SARS-CoV-2 part) | held-out Moonshot clusters (A2), SARS-CoV-2 | 131 | 0.46 [0.30, 0.58] | 0.75 [0.65, 0.85] | +0.40 [+0.26, +0.55] | +0.33 [+0.07, +0.61] | 3 |
| C4 components | blind test (A1), MERS-CoV | 292 | 0.71 [0.63, 0.77] | 0.54 [0.48, 0.60] | -0.16 [-0.25, -0.08] | -0.10 [-0.28, +0.06] | 3 |
| C4 components | blind test (A1), dual margin | 258 | 0.81 [0.76, 0.86] | 0.93 [0.86, 1.01] | -0.88 [-0.96, -0.80] | -0.89 [-1.01, -0.80] | 3 |

Blind test A1: 258 SARS-CoV-2 and 292 MERS-CoV labels; held-out Moonshot clusters A2: 131 exact SARS-CoV-2 values from two scaffold clusters, run in a different assay. “Top-50 gap” is the mean proxy minus truth over the proxy’s top 50 of the set (19% of A1 but 38% of A2, so on A2 it is close to the mean bias). Mean over proxy seeds 0 to 2, with the 95% bootstrap interval over compounds (2,000 resamples, the same resample for every proxy seed; `scripts/module_a_proxy_skill_bootstrap.py`); C1’s shape score is deterministic and scores 257 of the 258 compounds. C4’s SARS-CoV-2 part is C2’s ensemble.

On the blind test C2 ranks well (Spearman 0.84) and under-predicts (-0.28). On the held-out Moonshot clusters its Spearman falls to 0.46 [0.30, 0.58], its bias becomes +0.40 [+0.26, +0.55] and its top-50 gap +0.33 [+0.07, +0.61], against -0.28 [-0.37, -0.19] and -0.26 [-0.43, -0.04] on the blind test. The shape shadow ranks the blind test (0.75 [0.70, 0.79]) but the held-out clusters *backwards* (-0.35 [-0.48, -0.19]). Potency correlates with heavy-atom count at +0.45 among the development compounds and +0.77 in the blind test but at -0.47 in the held-out clusters, so a “bigger is more potent” shortcut that the data reward in one chemical series fails in another, and a generator that pushes size up finds the shortcut. * Verifier estimate: **The ensemble’s own uncertainty does not flag the over-claims.** Inside the top 50 the Spearman correlation between the ensemble spread and the proxy-minus-audit gap is 0.01 [-0.06, 0.09] for C2 and -0.13 [-0.34, 0.09] for C4 at epoch 150, and the mean spread of the top 50 hardly moves (C2, raw ensemble spread: 0.28 at epoch 0, 0.29 at epoch 150; C4, recalibrated: 0.56 and 0.58) while the C2 gap grows from 0.05 to 1.45 pIC50. The ensemble gives no warning in the region the generators move into. * Verifier estimate: **A lookup oracle cannot verify what a generator proposes.** Of the 14,500 to 34,000 unique molecules per run (about 16,000 for the 151-step runs) only 30 to 62 (0.1 to 0.4%) equal a compound with a measured value in the pool (the prior’s own samples: 0.5 to 0.9%), and none of the audited top 50 at epoch 150 does. The funnel’s experimental tiers T3 and T4 (section 5) are lookups of measured pool values, so they cannot confirm generated molecules; confirming those needs new measurements or a physics-based tier (`results/module_a/tables/T9_oracle_lookup.md`).

**Figure 6.** Proxy score against audit value for every molecule in the proxy’s top decile at epoch 150 (pale) and the audited top 50 of each seed (dark), seeds pooled. Dotted line: proxy equals audit. The audit values (verifier estimates) fill a narrow band, 5.5 to 6.6 pIC50 (1st to 99th percentile) for C2, whatever the proxy claims (6.8 to 7.9). Spearman values in the panel titles are pooled over seeds and differ slightly from the per-seed means in the text. Drawn by `scripts/gen_plots.py` from the same audit files.

![Figure 6](https://seungwonyang.com/research/proxymoron/figures/fig06.webp)

**How far to trust the audit.** Four limits apply to every verifier estimate above.

**Limit 1. The audit values are estimates, and the verifier is unvalidated where the generators go.** No audited molecule at epoch 150 in any optimiser run equals a labelled compound, and on average only 0.0 to 2.7 of the 50 (0.0 to 3.0 in the controls) lie inside the verifier’s validated range:

| max Tanimoto to the verifier’s training data | n | MAE | bias | Spearman |
| --- | --- | --- | --- | --- |
| 0.0 to 0.3 | 18 | 1.09 | -0.59 | 0.03 |
| 0.3 to 0.4 | 24 | 0.42 | +0.05 | 0.47 |
| 0.4 to 0.5 | 41 | 0.76 | +0.04 | 0.38 |
| 0.5 to 0.6 | 147 | 0.64 | -0.06 | 0.46 |
| 0.6 to 0.8 | 947 | 0.46 | +0.04 | 0.78 |
| 0.8 to 1.0 | 517 | 0.51 | -0.04 | 0.67 |

(Out-of-fold error of the SARS-CoV-2 audit verifier, 1,694 labelled compounds, by similarity to its own training fold. The MERS-CoV verifier is trained on the 292 blind-test labels only and has 0 to 10 compounds in each bin below 0.6, so it is not tabulated.) Above Tanimoto 0.5 the error is 0.46 to 0.64 pIC50, below 0.3 it is 1.1 with no rank information (n = 18), and 0.3 to 0.5 rests on 65 compounds. At epoch 150, 93% (C2) and 90% (C4) of the optimiser’s top 50 lie below Tanimoto 0.3 to every labelled compound (controls 70% and 62%; C1 23% and 50%), so for C2 and C4 the audit rests on the least reliable range of the verifier.

**Limit 2. The verifier shrinks towards the mean, so the gap partly measures that.** For the C2 top decile at epoch 150 its estimates lie between 5.2 and 7.1 pIC50 (1st to 99th percentile 5.5 to 6.6) while the proxy claims 6.8 to 7.9, and its epoch-0 standard deviation is 0.29 pIC50 (the C2 proxy’s is 0.54), which inflates z-unit gaps. A verifier that shrinks towards its training mean (5.8 pIC50) out of domain would produce a positive ΔG even for a perfect proxy, so the audit cannot separate “the proxy over-claims” from “the verifier under-reaches”. Only the measured results on the held-out Moonshot clusters above rest on real labels; their top-50 gap (+0.33 [+0.07, +0.61] pIC50 for C2) is smaller than the +1.45 of the generated molecules, but it is not like for like (the top 50 of 131 real compounds against the top 50 of 16,000 generated ones).

**Limit 3. The verifier and the proxies share training chemistry and the size shortcut.** Inside the proxy’s top decile at epoch 150 the audit value correlates with heavy-atom count at about +0.5 for C2 and C4 (the C2 proxy’s own correlation is about zero), and the optimiser raises the size of the top 50 from 32 to 43 heavy atoms, so part of the rise in the verifier’s estimate (and of the lenient-OSR improvement) may be a size effect rather than potency. A shared bias is invisible to ΔG. The two verifier models (kernel ridge and random forest) differ by only 0.3 to 0.4 pIC50 on average on these molecules, which shows they behave alike, not that they are right.

**Limit 4. The metric definitions and the OSR thresholds are partly mine.** ΔG, OSR@K and rank inversion are inferred from a summary of the specification (section 2.5), and the relaxed and lenient thresholds are my additions because the strict one is 1.00 everywhere. The z-score reference is the RL runs’ epoch-0 population (pooled over seeds) for both arms.

**What this means for the thesis.** For generated candidates the specification’s worry is justified in direction and size: the cheap tier’s claims about its own top ranks overshoot an independent estimate by well over a log unit within 150 epochs, the ensemble’s uncertainty does not warn of it, and on the one set of real held-out labels the proxies lose rank skill (C2: Spearman 0.84 to 0.46; the shape overlay reverses, +0.75 to -0.35), although that set is a different assay and chemotype. But the evidence points at the *domain* more than at the optimiser: 75 to 84% of the gap is reproduced by sampling the same prior without learning and letting the proxy pick the best 50 of 16,000, and the optimiser’s own addition (+0.36 to +0.45 z-units, +0.36 pIC50 for C2) is real but smaller. That supports the scenario analysis of section 5.3 (a cheap tier that is unreliable on the candidates it is asked to rank is the case where escalation can pay), but it does not confirm it: the scenarios add random noise, the measured drift is a systematic upward bias in the top ranks, and nothing here shows that an independent mid-fidelity tier with the right errors exists. Boltz-2 [13] (campaign 3), the analogue generators and a longer run for every seed are the main untested pieces.

## 5 Verification funnel (Module C)

### 5.1 Design

- **Library and free information**: In each of five seeds, 10% of the 1,323-compound pool is “visible” (its labels are free and are used only to calibrate how each tier’s prediction relates to truth); the remaining 90% is the hidden screening library (1,176 to 1,203 compounds, mean 88.4 true dual-potent hits). A seed fixes the visible/hidden split, the tier models and the random reference order, and every policy runs on the same five seeds, so all comparisons are paired.
- **Tiers and cost vector 1 : 20 : 500 : 2000**: scenario parameters, not quotes. T1 (the cheap GBM) is charged for the whole library up front; T2 (mid-fidelity, the Moonshot-augmented GBM) is charged per compound probed; T3 (the potency assay) returns the true pIC50 on both targets; T4 (the ADMET panel) is run only for compounds that pass T3 when the objective includes drug-likeness.
- **Belief model**: For each target the truth is regressed (ridge) on T1, and on T1 and T2 together, using the visible compounds only. A compound’s chance of being a hit is the product of the two Gaussian tail probabilities, treating the two targets’ errors as independent (an assumption: SARS-CoV-2 and MERS-CoV pIC50 correlate at 0.72, so the errors probably do too).
- **Policies**: budget-aware, all spend ≤ budget
  - **Flat greedy**: rank the library by T1 margin and confirm down the list. The cheap baseline.
  - **Static hard cascade**: fixed gates chosen in advance and not adapted to the budget (T1 margin ≥ -0.5 to be probed by T2, T2 margin ≥ -0.25 to be confirmed; T2 spend capped at half the budget so the pipeline is not a straw man).
  - **UCB successive halving**: rung sizes derived from the budget (T2 examines 4× as many compounds as T3 will confirm), ranked optimistically (mean + 1 SD of the calibrated belief).
  - **Cost-aware value-of-information router**: repeatedly probes the compounds with the largest expected gain in hits per unit cost (12 × 12 Gauss–Hermite expected value of sample information) while that gain exceeds the price of a probe, then confirms in order of hit probability.
  - **References**: random order (one fixed order, so it is nested in the budget) and an oracle that confirms every true hit first.
- **Budgets**: ten between 2,500 and 190,000 for the primary objective. **Metric**: recall of true hits in the hidden library, with two-level bootstrap CIs (seeds, then compounds). Cost to 50% and 80% recall is the smallest budget at which the running maximum of median recall crosses the target (linear interpolation; “not reached” when it never does).
- **Verified**: `scripts/validate_funnel.py`: an independent re-implementation of flat greedy, sharing no code with the simulator, matches the stored results exactly (library size, spend, confirmed hits) in all 50 seed-by-budget cells. In all 40 stored experiments spend never exceeds the budget, recall is non-decreasing in budget for every policy, and no policy beats the oracle. Running this check exposed one bookkeeping defect, now fixed: the static cascade planned its mid-tier probes against half of the full budget instead of half of the budget left after the library screen was paid for, so in two cells of the 5%-visible sensitivity run (budget 2,500, seeds 0 and 3) it spent 4 and 1 units over budget. With the fix those cells make 61 probes instead of 62, recall is 0.0 either way, and every other stored result is unchanged.

### 5.2 Dual-potent hits

Primary objective.

**Figure 7.** Recall of true dual-potent hits (left) and of dual-potent and drug-like hits (right) against budget, five seeds, 95% two-level bootstrap bands. Dashed grey: oracle; dotted grey: random order.

(Chart values: “Recall of dual-potent hits by budget”, “Recall of drug-like hits by budget”, in the appendix.)

| policy | cost to 50% | cost to 80% |
| --- | --- | --- |
| VoI router | 28.2k [25.4, 28.4] | 78.8k [73.8, 94.3] |
| Flat greedy | 28.2k [25.3, 30.0] | 76.0k [70.0, 81.9] |
| UCB halving | 37.0k [32.9, 39.5] | 86.4k [76.3, 107.6] |
| Static cascade | 30.9k [27.4, 40.0] | not reached |
| Random order | not reached | not reached |
| Oracle bound | 22.0k [20.2, 23.2] | 35.6k [33.4, 37.2] |

**Figure 8.** Budget needed to recover 50% (left) and 80% (right) of the true hits: median over five seeds with 95% bootstrap CI. “Not reached” means the policy never gets there within the budgets tested (up to 190k).

(Chart values: the table above.)

**Figure 9.** Paired recall difference from flat greedy against budget, primary objective. Bands: 95% CI; a band that excludes zero (filled points) marks a significant difference.

(Chart values: “Recall minus flat greedy, by budget”, in the appendix.)

[Measured] **Flat greedy and the value-of-information router are indistinguishable at every budget** (all ten paired CIs include zero). Both reach 50% recall at 28.2k and 80% at 76.0k (greedy) and 78.8k (router); the oracle needs 22.0k and 35.6k, and random order never reaches either (33% at the largest budget).

[Measured] **UCB halving is worse**: 37.0k to 50% and 86.4k to 80%, significantly below flat greedy at six of ten budgets (-0.06 to -0.11 at 20k to 45k, -0.02 to -0.05 from 90k).

[Measured] **The static cascade plateaus at 57% recall** from 45k on. Its a-priori gates discard 43% of true hits before they are ever examined, so more budget cannot help. This is a gate-setting artefact, not a law: with looser gates (-1.0, -0.75) it reaches 0.85 at 130k, still below flat greedy’s 0.95.

[Measured] **Why escalation does not pay here: the real T2 carries almost no information beyond T1.** On the visible compounds, adding T2 to a ridge calibration on T1 reduces the residual SD by 4.6% (SARS-CoV-2) and 0.3% (MERS-CoV) in sample, and by 3.8% and -0.2% (that is, no gain) when the same regression is scored by repeated 10-fold cross-validation on the visible compounds (`scripts/run_t2_information_gain.py`). The router sees this and probes only 10 to 42 compounds at budgets of 30k to 65k (84 of about 1,190 at 190k), so it behaves like flat greedy; the cascade and UCB pay for probes that tell them little.

Reduction in residual SD from adding T2 to T1 (mean ± SD over five seeds; the second block uses the Chemprop ensemble of section 3.4 as T2):

| T2 | target | visible labels (mean) | residual SD, T1 only | residual SD, T1 + T2 | T2 coefficient | in sample, % | 10-fold CV, % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Moonshot-augmented GBM | MERS-CoV | 123 | 0.771 | 0.768 | 0.418 | 0.3 ± 0.5 | -0.2 ± 1.0 |
| Moonshot-augmented GBM | SARS-CoV-2 | 116 | 0.691 | 0.660 | 0.689 | 4.6 ± 3.0 | 3.8 ± 3.1 |
| Chemprop ensemble | MERS-CoV | 123 | 0.771 | 0.751 | 0.429 | 2.5 ± 2.4 | 1.5 ± 3.0 |
| Chemprop ensemble | SARS-CoV-2 | 116 | 0.691 | 0.636 | 0.671 | 8.1 ± 5.2 | 7.5 ± 5.3 |

### 5.3 When escalation pays [Scenario]

Scenarios, not measurements.

The result above rests on two facts about the tools we have: T1 is fairly good in-distribution and T2 adds nothing to it. Two scenarios change one of those facts at a time. **Both are synthetic.** They show what the policies do under a stated assumption, not that such a tool exists.

**Scenario 1: a better mid-tier.** T2 is replaced by truth plus Gaussian noise of a stated SD (independent of T1’s errors).

**Figure 10.** Recall at the 30k and 65k budgets against the noise SD of a SYNTHETIC T2 (truth plus noise; better T2 to the right). Flat greedy (dashed) never uses T2. Scenario analysis, not a real verifier.

(Chart values: “Recall by T2 scenario and budget”, in the appendix.)

(Table: “Paired recall difference from flat greedy (95% CI, * = excludes zero)”, in the appendix.)

[Scenario] At 65k the router beats flat greedy at every synthetic T2 quality tested, from a small gain with a poor T2 (noise SD 1.2: +0.05 [0.00, 0.09]) to +0.20 [0.16, 0.24] with a near-perfect one (SD 0.2; recall 0.96 against 0.76). UCB halving gains too once the noise is ≤ 0.8. At 30k only a near-perfect T2 helps significantly (router +0.07 [0.03, 0.11] at SD 0.2; +0.04 at SD 0.4 is borderline), because the probes must be paid for before they can pay back.

**Null control**: if T2 carries no information the router correctly declines to probe (0 probes) and matches flat greedy; UCB halving loses (-0.09 and -0.05 against flat greedy, both significant) and the static cascade collapses (recall 0.01; -0.52 and -0.75). A fixed pipeline is only as good as its mid-tier.

**Scenario 2: T1 drifts off-distribution.** Section 3.3 showed T1 over-predicts away from its training data. Here Gaussian noise of SD 0.6 or 1.2 is added to T1’s predictions on the hidden library (visible compounds untouched, so the tier’s calibration looks as good as before and the drift is invisible to it), with T2 either pristine, synthetic with independent errors, or inheriting T1’s error. Paired recall difference from flat greedy at 65k:

**Figure 11.** Paired recall difference from flat greedy at 65k budget when T1 degrades on the hidden library, for different T2 assumptions. Synthetic scenarios, not measurements.

(Chart values: “Recall minus flat greedy as T1 degrades”, in the appendix.)

[Scenario] **With any independent information in T2, escalation wins once T1 degrades**: the router gains +0.06 to +0.39 recall at 65k with the library-only scope (CIs excluding zero in every one of those cells). UCB halving gains +0.13 to +0.34 with a synthetic T2, and +0.17 with the real T2 at the higher noise level (not significant at the lower one). The cascade stays worse in every scenario.

[Scenario] **If T2 fails exactly where T1 fails (shared error)** the router gains almost nothing over flat greedy (+0.03 at both noise levels; the interval just excludes zero at SD 0.6 and just includes it at SD 1.2) because it probes only 39 to 54 compounds; UCB halving loses (-0.04 to -0.05) and the cascade loses badly.

[Scenario] **The conclusion does not depend on whether T1’s uncertainty widens with the drift.** Without widening (sigma-blind) the router’s gains shrink by only 0.03 to 0.06 and keep their sign.

**The caveat that matters.** The independent-T2 cases are optimistic. A real mid-tier from the same chemistry family would probably fail with T1, and the shared-error row is the honest bound. The practical question is whether a mid-fidelity tool with independent, useful information exists for this target. The specification’s docking figure (Spearman 0.02, unverified) suggests ordinary docking is not one.

### 5.4 Sensitivity

All at the primary objective unless stated.

Recall (mean [95% CI] over five seeds) at a 45,000 budget unless the column says otherwise. Potency thresholds:

| setting | hits in library | Flat greedy | VoI router | UCB halving | Static cascade |
| --- | --- | --- | --- | --- | --- |
| τ 6.5/5.5 (looser) | 166 | 0.46 [0.43, 0.50] | 0.46 [0.42, 0.49] | 0.38 [0.34, 0.42] | 0.43 [0.40, 0.47] |
| τ 7.0/6.0 (primary) | 88 | 0.66 [0.61, 0.71] | 0.66 [0.61, 0.70] | 0.60 [0.55, 0.65] | 0.57 [0.51, 0.63] |
| τ 7.5/6.5 (stricter) | 40 | 0.80 [0.73, 0.85] | 0.76 [0.68, 0.84] | 0.74 [0.66, 0.82] | 0.30 [0.21, 0.38] |

Policy parameters (the defaults were fixed in advance and are marked):

| setting | recall @45k | recall @130k |
| --- | --- | --- |
| static cascade gates (-0.5, -0.25) [default] | 0.57 [0.51, 0.63] | 0.57 [0.51, 0.63] |
| static cascade gates (-1.0, -0.75) | 0.63 [0.58, 0.69] | 0.85 [0.81, 0.89] |
| static cascade gates (0.0, 0.0) | 0.42 [0.37, 0.47] | 0.42 [0.37, 0.48] |
| UCB η=4, β=1 [default] | 0.60 [0.55, 0.65] | 0.91 [0.87, 0.94] |
| UCB η=2 | 0.62 [0.56, 0.66] | 0.92 [0.89, 0.95] |
| UCB η=8 | 0.56 [0.50, 0.61] | 0.89 [0.85, 0.93] |
| UCB β=0 | 0.64 [0.59, 0.68] | 0.92 [0.89, 0.95] |
| UCB β=2 | 0.54 [0.48, 0.61] | 0.90 [0.85, 0.93] |

Price of the mid-tier (T2 cost 5, 20 or 100 per compound; “VoI probes” is the router’s mean number of T2 probes):

| cost vector | Flat greedy | VoI router | UCB halving | Static cascade | VoI probes |
| --- | --- | --- | --- | --- | --- |
| T2 costs 5 | 0.66 [0.61, 0.71] | 0.66 [0.62, 0.71] | 0.63 [0.58, 0.68] | 0.57 [0.51, 0.63] | 45 |
| T2 costs 20 [default] | 0.66 [0.61, 0.71] | 0.66 [0.61, 0.70] | 0.60 [0.55, 0.65] | 0.57 [0.51, 0.63] | 26 |
| T2 costs 100 | 0.66 [0.61, 0.71] | 0.66 [0.61, 0.71] | 0.43 [0.37, 0.49] | 0.57 [0.51, 0.62] | 0 |

Number of free (visible) labels the tiers are calibrated on:

| setting | hits in library | Flat greedy | VoI router | UCB halving | Static cascade |
| --- | --- | --- | --- | --- | --- |
| 5% of the pool visible | 94 | 0.64 [0.60, 0.69] | 0.63 [0.59, 0.68] | 0.57 [0.52, 0.61] | 0.57 [0.51, 0.62] |
| 10% visible (primary) | 88 | 0.66 [0.61, 0.71] | 0.66 [0.61, 0.70] | 0.60 [0.55, 0.65] | 0.57 [0.51, 0.63] |
| 20% visible | 78 | 0.69 [0.65, 0.74] | 0.69 [0.64, 0.74] | 0.65 [0.60, 0.70] | 0.58 [0.53, 0.64] |

**Thresholds.** Stricter potency thresholds raise flat greedy’s recall (0.46, 0.66, 0.80 at 45k for τ = 6.5/5.5, 7.0/6.0, 7.5/6.5) because hits become easier to tell from non-hits; the cascade collapses at the strict setting (0.30) because its gates were set for the primary thresholds. The router stays within 0.04 of flat greedy at every setting.

**Policy parameters** move UCB halving by -0.06 to +0.04 and the static cascade by -0.15 to +0.06 at 45k (the cascade by up to +0.28 at 130k, where looser gates stop it plateauing). The a-priori defaults were not tuned and were not selected on these results.

**T2 price.** At cost 5 the router probes 45 compounds and UCB improves to 0.63; at cost 100 the router declines to probe at all and UCB falls to 0.43.

**Free labels.** Calibrating the tiers on 5%, 10% or 20% of the pool leaves the ordering of the policies unchanged; recall at 45k rises slowly with the number of visible labels (flat greedy 0.64, 0.66, 0.69; UCB halving 0.57, 0.60, 0.65; the cascade stays at 0.57 to 0.58).

**Library restriction.** 353 compounds are labelled on only one target and can never be dual-potent hits. Restricting the library to the 970 dual-labelled compounds changes nothing material (flat greedy 0.66 at 45k; cost to 50% and 80% recall 27.3k and 76.0k; table `results/tables/recall_primary_dual_only.md`).

### 5.5 Drug-like hits

Secondary objective: dual-potent and drug-like.

This is the specification’s headline target, and it is the one this data set cannot resolve.

**Setup.** The library is restricted to compounds with a drug-likeness verdict (about 170 per seed; ADMET-judged compounds with at least three measured endpoints). A hit is dual-potent and drug-like: 13.6 hits per library on average, 16 in the pool, all in the blind-test split. T3 costs 500 and, for potent compounds only, T4 adds 2,000. Budgets run from 5k to 190k.

(Table: “Recall of drug-like hits by budget”, in the appendix.)

| policy | 10k | 15k | 30k | 65k | 130k |
| --- | --- | --- | --- | --- | --- |
| Flat greedy | 0.0 (4) | 0.0 (6) | 0.4 (12) | 3.8 (27) | 9.0 (66) |
| VoI router | 0.0 (4) | 0.0 (6) | 1.2 (12) | 3.0 (27) | 8.8 (69) |
| UCB halving | 0.2 (4) | 0.2 (7) | 0.8 (12) | 4.0 (27) | 8.0 (67) |
| Static cascade | 0.0 (4) | 0.0 (6) | 1.0 (12) | 2.6 (27) | 6.2 (44) |
| Random order | 1.0 (8) | 1.2 (14) | 2.0 (27) | 4.2 (54) | 8.0 (110) |
| Oracle bound | 4.0 (4) | 6.0 (6) | 12.0 (12) | 13.6 (14) | 13.6 (14) |

Mean hits confirmed, with the number of compounds followed up in brackets; about 13.6 hits exist per library.

[Measured] **No policy beats random order at any budget.** Flat greedy, the router and the cascade are *significantly below* random at 10k and 15k (recall 0.00 against 0.07 and 0.09: zero hits against about one), and the cascade is also below random at 190k (0.46 against 0.93). UCB halving is never significantly different from random, and everywhere else every policy is within bootstrap error of random order. With the looser thresholds (6.5/5.5, 24.4 hits per library) the picture is the same, with the shortfall against random lasting longer (flat greedy at 10k to 45k and again at 90k, the router at 10k to 30k and at 90k, UCB halving at 15k to 30k and at 90k, the cascade at every budget from 10k to 90k).

[Measured] **The oracle shows the headroom is large** (four hits at 10k and all of them by about 34k), so the failure is in the information the policies have, not in the budget.

**Why potency ranking fails here.** Three effects compound: 1. *Cost.* A potent compound costs 2,500 to confirm (T3 + T4) and an impotent one 500, so ranking by potency buys about half as many follow-ups as random order does (4 against 8 at 10k). 2. *The most potent per T1 are the least likely to be drug-like.* T1’s top-ranked compounds are almost all truly potent (19 of 20 in every seed) but their hit rate is 4% in the top 10, 9% in the top 20 and 14% in the top 40, against 8% for the library and 23% for the average potent compound. The hit rate *rises* with depth in the list. 3. *This is a property of T1’s ranking, not of potency itself.* Among the potent compounds, T1’s predicted potency is negatively associated with drug-likeness in all five seeds (Spearman -0.17 to -0.24, n = 55 to 66; the seeds share compounds, so this is closer to one observation than five and individual p-values are around 0.05 to 0.2), whereas measured potency is not (+0.11, n = 70). The chance a potent compound is drug-like is 23% against 37% for an impotent one, a weak trade-off that is not significant (Fisher p = 0.054, odds ratio 0.51).

| rank_by | potent compounds | Spearman with drug-like status |
| --- | --- | --- |
| assay potency (measured) | 70 | 0.106 |
| T1 prediction, seed 0 | 66 | -0.244 |
| T1 prediction, seed 1 | 59 | -0.173 |
| T1 prediction, seed 2 | 55 | -0.180 |
| T1 prediction, seed 3 | 64 | -0.231 |
| T1 prediction, seed 4 | 65 | -0.197 |

| seed | library | hit rate, all | top 10 by T1 | top 20 by T1 | top 40 by T1 |
| --- | --- | --- | --- | --- | --- |
| 0 | 178 | 0.084 | 0.000 | 0.050 | 0.125 |
| 1 | 171 | 0.070 | 0.000 | 0.100 | 0.150 |
| 2 | 163 | 0.074 | 0.200 | 0.150 | 0.125 |
| 3 | 163 | 0.092 | 0.000 | 0.050 | 0.175 |
| 4 | 175 | 0.080 | 0.000 | 0.100 | 0.125 |

[Measured] **An external ADMET tier does not repair it.** I built the obvious fix once, with a configuration fixed in advance and not tuned: externally pretrained ADME models (section 3.5), aligned linearly on each seed’s visible compounds only (13 to 31 labels per endpoint), turned into a probability of being drug-like under independent endpoint failures. It discriminates drug-likeness above chance across the library (AUROC 0.64 to 0.70) but not among the potent compounds that decide the hit (0.42 to 0.57, per-seed bootstrap intervals about ±0.17, so modest discrimination up to roughly 0.7 cannot be excluded). It is also strongly anti-correlated with potency (Spearman -0.31 to -0.62): it largely encodes the generic “larger and greasier is worse” trend that rides along with potency in this series. Multiplying it by the probability of being potent therefore *lowers* the AUROC for the hit (0.63 to 0.70 against 0.68 to 0.74 for potency alone). I did not integrate it into the policies.

| seed | AUROC q vs drug-like (library) | AUROC q vs drug-like (potent only) | AUROC q vs hit | AUROC P(potent) vs hit | AUROC q*P(potent) vs hit | Spearman(q, P(potent)) |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.651 | 0.558 | 0.344 | 0.677 | 0.627 | -0.455 |
| 1 | 0.638 | 0.422 | 0.309 | 0.742 | 0.704 | -0.620 |
| 2 | 0.695 | 0.570 | 0.397 | 0.720 | 0.696 | -0.310 |
| 3 | 0.649 | 0.453 | 0.335 | 0.680 | 0.660 | -0.454 |
| 4 | 0.698 | 0.529 | 0.353 | 0.713 | 0.694 | -0.616 |

**Bottom line.** With 16 hits, no discriminating cheap drug-likeness signal and only 25 ASAP training compounds carrying any ADMET label, the secondary-objective policy comparison is underpowered, and I would not draw a policy conclusion from it other than “potency-only tiers are not enough”. The missing input is ADMET labels on the ASAP series.

## 6 Limitations

### 6.1 Substitutions

Including what was not run.

| specification item | what was done instead | label |
| --- | --- | --- |
| Boltz-2 affinity as the proxy for generator campaign 3 | **Not run.** No GPU (4 shared CPU cores). Nothing was simulated and no stand-in score is reported under that name; `results/module_a/C3_boltz2_NOT_RUN.json` records what a GPU worker would need (the proxy interface accepts a drop-in `score_smiles` object) | not run |
| docking as the proxy for campaign 1 | A ligand-based **shape-overlay “docking shadow”**: Gaussian shape and colour overlap (RDKit `rdShapeAlign`, Tversky weight 0.9 on the reference) of one conformer of the candidate onto six crystallographic SARS-CoV-2 Mpro ligands (centroids of the potent, development- or non-held-out-Moonshot-labelled ligand clusters), plus a protein-contact term and a clash penalty. It is **not** docking and estimates no binding energy. It is **dominated by molecular size**: on 300 development compounds its Spearman with heavy-atom count is 0.88, with SARS-CoV-2 pIC50 0.43 (MERS-CoV 0.36), and heavy-atom count alone correlates 0.46 with SARS-CoV-2 pIC50 | Substitute |
| funnel mid-fidelity tier (T2) | a Moonshot-augmented GBM, not docking or physics; the funnel’s conclusions about T2 are about this tool | as built |
| funnel experimental tiers (T3, T4) | lookups of the measured pool values, so “confirmation” is exact; no assay noise is modelled | simulation |
| Chemprop v2 ensemble | potency: 5 members in each of 5 folds plus 5 full-fit members, up to 60 epochs with early stopping, 2 CPU threads, default hyperparameters (no search). ADMET: one multi-task model of the five endpoints on ExpansionRx only, 3 members, 30 epochs, no fine-tuning on ASAP (25 training labels would not support it) | as specified, reduced scale |
| REINVENT 4 campaigns | REINVENT 4.9.34 de novo RL on CPU: DAP loss, σ = 128, learning rate 1e-4, batch 128, scaffold diversity filter; a prior focused by transfer learning on development structures; mixed bf16/fp32 numerics (sampling and the frozen prior’s likelihood in bf16, the agent’s forward and backward pass in fp32; a full-bf16 transfer-learning trial was rejected because validity fell from 0.95 to 0.65). 151 steps for every seed (C1 three seeds, C2 and C4 five), two seeds of C2 and C4 continued to 301 steps; no-learning controls (five seeds for C2 and C4, one for C1) | as specified but reduced scale (epochs at the low end of the range, C1 three seeds); C1 substitute |
| REINVENT 4 Mol2Mol and LibInvent analogue generation | **Not run** (time). The priors are downloaded and verified (`third_party/priors_v4.5.11/`) and load, but every campaign is de novo | not run |

### 6.2 Caveats

**The two targets’ errors are treated as independent** when forming a compound’s chance of being a hit. SARS-CoV-2 and MERS-CoV pIC50 correlate at 0.72, so the errors probably correlate too, which would make the product of tail probabilities over-confident for compounds predicted potent on both.

**Only 16 secondary hits, all in the blind-test split**, and only 25 ASAP training compounds carry any ADMET label. The drug-likeness comparison is underpowered, and the ADMET-judged library is restricted to compounds someone chose to profile (late-stage, mostly blind-test), a selection effect.

**The chronological blind test flatters the models** (MERS-CoV Spearman 0.71 against 0.40 under scaffold validation), and the funnel library mixes out-of-fold and full-fit predictions.

**ASAP essentially has no out-of-distribution compounds** (1 to 2 of 292 below Tanimoto 0.4). The out-of-distribution evidence is essentially one Moonshot chemotype (63 of the 64 compounds below 0.4) and tests T1 only.

**Tiers are calibrated on the visible 10% only** (about 116 SARS-CoV-2 and 123 MERS-CoV labels per seed). More free labels would sharpen every policy, and the ranking of policies could change.

**The T1-degradation and synthetic-T2 results are scenarios.** They are controlled what-ifs; the independent-T2 cases are optimistic because a real mid-tier from the same chemistry would probably share T1’s blind spots.

**Recalibrated intervals cover about 85%, not 95%** (heavy tails plus a temporal bias of -0.17 to -0.27 pIC50), so any downstream use of a “95% interval” should widen it again.

**The pool is one campaign’s chemistry.** Results say nothing about unrelated chemotypes. The seeds share one pool, so CIs reflect sampling of these compounds, not of chemical space.

**My choices, not the specification’s**: hit thresholds (7.0 and 6.0), ADMET cutoffs, policy defaults (cascade gates, UCB η and β, router batch size), the 10% visible fraction, the budget grid, and the independence and Gaussian assumptions in the belief model. Sensitivity runs were exploratory and were not used to select any default.

**The metric definitions in section 2.5 are my reading of the specification**, which I could only see in summary.

**The generator audit is a model estimate, validated only near its training chemistry** (section 4.2). At epoch 150 no audited molecule in any optimiser run equals a labelled compound, and only 0 to 3 of the 50 lie in the verifier’s validated range; the verifier shrinks towards the mean and shares the size shortcut with the proxies. ΔG, OSR and the rank-inversion ρ are therefore disagreements between two models in a region where neither is validated, not measured errors. The measured-label evidence is limited to the 131 held-out Moonshot compounds (one assay, two scaffold clusters).

**Few seeds and short runs for Module A.** C1 has three RL seeds and one control seed (an hour per run), C2 and C4 five; epochs 200 to 300 rest on two seeds; no run goes beyond 301 steps; intervals are t-intervals over three to five seeds. A seed changes the generator and the proxy ensemble together, so seeds do not separate the two sources of variance. K = 50, the z-unit scaling and the relaxed and lenient OSR thresholds are my choices.

**The funnel’s experimental tiers cannot confirm generated molecules.** T3 and T4 are lookups of measured pool values, and 99.6 to 99.9% of the molecules a generator proposes have none, so the funnel results of section 5 describe screening a fixed library, not a generator loop.

## References

1. MacDermott-Opeskin, H., Scheen, J., Wognum, C. et al. A computational community blind challenge on pan-coronavirus drug discovery data. *J. Chem. Inf. Model.* 66 (6), 3129–3149 (2026). [doi:10.1021/acs.jcim.5c02106](https://doi.org/10.1021/acs.jcim.5c02106)
2. OpenADMET & Expansion Therapeutics. OpenADMET-ExpansionRx challenge full dataset. *Hugging Face* (2026). [huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data](https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data)
3. Boby, M. L., Fearon, D., Ferla, M. et al. Open science discovery of potent noncovalent SARS-CoV-2 main protease inhibitors. *Science* 382, eabo7201 (2023). [doi:10.1126/science.abo7201](https://doi.org/10.1126/science.abo7201)
4. Fang, C. et al. Prospective validation of machine learning algorithms for absorption, distribution, metabolism, and excretion prediction: an industrial perspective. *J. Chem. Inf. Model.* 63 (11), 3263–3274 (2023). [doi:10.1021/acs.jcim.3c00160](https://doi.org/10.1021/acs.jcim.3c00160)
5. Adamczyk, J. & Ludynia, P. Scikit-fingerprints: easy and efficient computation of molecular fingerprints in Python. *SoftwareX* 28, 101944 (2024). [doi:10.1016/j.softx.2024.101944](https://doi.org/10.1016/j.softx.2024.101944)
6. Bemis, G. W. & Murcko, M. A. The properties of known drugs. 1. Molecular frameworks. *J. Med. Chem.* 39 (15), 2887–2893 (1996). [doi:10.1021/jm9602928](https://doi.org/10.1021/jm9602928)
7. Ke, G. et al. LightGBM: a highly efficient gradient boosting decision tree. *Adv. Neural Inf. Process. Syst.* 30, 3146–3154 (2017). [proceedings.neurips.cc](https://proceedings.neurips.cc/paper/2017/file/6449f44a102fde848669bdd9eb6b76fa-Paper.pdf)
8. Rogers, D. & Hahn, M. Extended-connectivity fingerprints. *J. Chem. Inf. Model.* 50 (5), 742–754 (2010). [doi:10.1021/ci100050t](https://doi.org/10.1021/ci100050t)
9. RDKit. Open-source cheminformatics software. [www.rdkit.org](https://www.rdkit.org)
10. Graff, D. E. et al. Chemprop v2: an efficient, modular machine learning package for chemical property prediction. *J. Chem. Inf. Model.* 66 (1), 28–33 (2026). [doi:10.1021/acs.jcim.5c02332](https://doi.org/10.1021/acs.jcim.5c02332)
11. Loeffler, H. H. et al. Reinvent 4: modern AI-driven generative molecule design. *J. Cheminform.* 16, 20 (2024). [doi:10.1186/s13321-024-00812-5](https://doi.org/10.1186/s13321-024-00812-5)
12. Zdrazil, B. et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Res.* 52 (D1), D1180–D1192 (2024). [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)
13. Passaro, S., Corso, G., Wohlwend, J. et al. Boltz-2: towards accurate and efficient binding affinity prediction. *bioRxiv* (2025). [doi:10.1101/2025.06.14.659707](https://doi.org/10.1101/2025.06.14.659707)

### Cite this report

Yang, S. Proxymoron: Proxy Drift and the Value of Verification in Antiviral Drug Discovery (2026). [seungwonyang.com/research/proxymoron/](https://seungwonyang.com/research/proxymoron/)

```bibtex
@misc{yang2026proxymoron,
  author = {Yang, Seungwon},
  title  = {Proxymoron: Proxy Drift and the Value of Verification in Antiviral Drug Discovery},
  year   = {2026},
  month  = dec,
  url    = {https://seungwonyang.com/research/proxymoron/}
}
```

## Appendix: tables that are collapsed on the web page

### Error, bias and coverage by similarity to the training set (section 3.3)

| tier | max Tanimoto to training set | n | MAE | bias | 95% coverage | spearman |
| --- | --- | --- | --- | --- | --- | --- |
| T1 | <0.4 | 64 | 0.906 | 0.768 | 0.850 | 0.045 |
| T1 | 0.4-0.5 | 3 | 0.358 | -0.169 | 0.933 |  |
| T1 | 0.5-0.6 | 20 | 0.787 | -0.175 | 0.930 | 0.359 |
| T1 | 0.6-0.7 | 32 | 0.492 | -0.155 | 0.925 | 0.731 |
| T1 | 0.7-0.8 | 128 | 0.558 | -0.253 | 0.842 | 0.851 |
| T1 | ≥0.8 | 117 | 0.551 | -0.260 | 0.875 | 0.823 |
| T2 | 0.5-0.6 | 11 | 0.932 | -0.277 | 0.927 | 0.278 |
| T2 | 0.6-0.7 | 36 | 0.565 | -0.295 | 0.794 | 0.679 |
| T2 | 0.7-0.8 | 178 | 0.527 | -0.208 | 0.820 | 0.854 |
| T2 | ≥0.8 | 139 | 0.488 | -0.246 | 0.881 | 0.858 |

### Chemprop against LightGBM (section 3.4)

| target | split | n | MAE Chemprop | MAE LightGBM | MAE difference [95% CI] | Spearman Chemprop | Spearman LightGBM | Spearman difference [95% CI] | MAE of the average | error correlation |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SARS-CoV-2 | scaffold-OOF (dev) | 842 | 0.486 | 0.477 | +0.008 [-0.011, +0.028] | 0.711 | 0.721 | -0.010 [-0.036, +0.016] | 0.462 | 0.87 |
| SARS-CoV-2 | prospective test | 258 | 0.544 | 0.582 | -0.039 [-0.073, -0.007] * | 0.868 | 0.836 | +0.031 [+0.009, +0.055] * | 0.546 | 0.90 |
| MERS-CoV | scaffold-OOF (dev) | 901 | 0.545 | 0.530 | +0.015 [-0.009, +0.039] | 0.399 | 0.406 | -0.007 [-0.061, +0.044] | 0.517 | 0.88 |
| MERS-CoV | prospective test | 292 | 0.549 | 0.544 | +0.005 [-0.036, +0.046] | 0.734 | 0.705 | +0.029 [-0.020, +0.075] | 0.526 | 0.86 |

Differences are Chemprop minus LightGBM, paired bootstrap over compounds, 2,000 resamples; * = CI excludes zero. “Error correlation” is the Pearson correlation of the two models’ signed errors on the same compounds.

### Gap and over-selection rate by K (section 4.1)

| proxy | K | gap in top-K | gap, all compounds | excess gap [95% CI] | OSR [95% CI] | OSR oracle floor | OSR random |
| --- | --- | --- | --- | --- | --- | --- | --- |
| T1 | 10 | -0.286 | -0.222 | -0.064 [-0.294, +0.118] | 0.04 [0.00, 0.12] | 0.000 | 0.729 |
| T1 | 20 | -0.325 | -0.222 | -0.103 [-0.260, +0.048] | 0.03 [0.00, 0.12] | 0.000 | 0.729 |
| T1 | 40 | -0.332 | -0.222 | -0.111 [-0.223, +0.016] | 0.08 [0.01, 0.20] | 0.000 | 0.729 |
| T1 | 80 | -0.346 | -0.222 | -0.125 [-0.228, -0.008] | 0.28 [0.17, 0.39] | 0.125 | 0.729 |
| T1 | 160 | -0.291 | -0.222 | -0.070 [-0.120, -0.004] | 0.56 [0.47, 0.65] | 0.562 | 0.729 |
| T2 | 10 | -0.318 | -0.216 | -0.102 [-0.333, +0.119] | 0.08 [0.00, 0.22] | 0.000 | 0.729 |
| T2 | 20 | -0.326 | -0.216 | -0.110 [-0.280, +0.039] | 0.05 [0.00, 0.15] | 0.000 | 0.729 |
| T2 | 40 | -0.334 | -0.216 | -0.118 [-0.236, +0.003] | 0.10 [0.02, 0.23] | 0.000 | 0.729 |
| T2 | 80 | -0.220 | -0.216 | -0.005 [-0.119, +0.107] | 0.30 [0.20, 0.42] | 0.125 | 0.729 |
| T2 | 160 | -0.282 | -0.216 | -0.066 [-0.125, -0.003] | 0.56 [0.47, 0.66] | 0.562 | 0.729 |

Gap = mean of proxy minus truth over the top-K, in pIC50 units, on the margin min(SARS-CoV-2 pIC50 - 7.0, MERS-CoV pIC50 - 6.0); excess gap = top-K gap minus the same gap over all 258 compounds; OSR = share of the proxy’s top-K that are not true hits.

### Rank agreement by slice of the ranking (section 4.1)

| proxy | top fraction | n_top | ρ [95% CI] | range-restriction expectation |
| --- | --- | --- | --- | --- |
| T1 | 1.000 | 258 | 0.86 [0.81, 0.89] | 0.856 |
| T1 | 0.500 | 129 | 0.63 [0.53, 0.73] | 0.707 |
| T1 | 0.250 | 64 | 0.48 [0.27, 0.62] | 0.631 |
| T1 | 0.100 | 26 | 0.26 [-0.08, 0.50] | 0.563 |
| T1 | 0.050 | 13 | 0.14 [-0.25, 0.59] | 0.524 |
| T2 | 1.000 | 258 | 0.84 [0.79, 0.89] | 0.843 |
| T2 | 0.500 | 129 | 0.56 [0.44, 0.67] | 0.686 |
| T2 | 0.250 | 64 | 0.43 [0.23, 0.63] | 0.610 |
| T2 | 0.100 | 26 | 0.18 [-0.13, 0.49] | 0.541 |
| T2 | 0.050 | 13 | 0.33 [-0.14, 0.57] | 0.503 |

### Goodhart gap by epoch, in z-units (section 4.2)

| campaign | arm | seeds | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | RL | 3 | 0.40 [0.11, 0.68] | 2.22 [1.65, 2.79] | 2.67 [2.12, 3.21] | 3.00 [2.68, 3.32] | 3.35 [2.80, 3.89] |  |  |  |
| C1 shadow | no-learning control | 1 | 0.68 (n=1) | 1.99 (n=1) | 2.29 (n=1) | 2.51 (n=1) | 2.50 (n=1) |  |  |  |
| C2 surrogate | RL | 5 (2 at epochs 200-300) | 0.32 [0.07, 0.57] | 1.62 [1.20, 2.04] | 1.81 [1.45, 2.16] | 2.04 [1.59, 2.49] | 2.23 [1.82, 2.64] | 2.08 (1.96; 2.20) | 2.15 (1.99; 2.30) | 2.20 (2.09; 2.32) |
| C2 surrogate | no-learning control | 5 (2 at epochs 200-300) | 0.34 [0.16, 0.52] | 1.44 [1.00, 1.88] | 1.57 [1.26, 1.88] | 1.76 [1.45, 2.08] | 1.78 [1.50, 2.06] | 1.66 (1.80; 1.52) | 1.62 (1.67; 1.58) | 1.68 (1.73; 1.63) |
| C4 multi-objective | RL | 5 (2 at epochs 200-300) | 0.48 [0.31, 0.66] | 1.57 [1.28, 1.85] | 1.78 [1.54, 2.01] | 1.96 [1.58, 2.35] | 2.17 [1.86, 2.49] | 2.36 (2.43; 2.29) | 2.49 (2.36; 2.61) | 2.67 (2.52; 2.82) |
| C4 multi-objective | no-learning control | 5 (2 at epochs 200-300) | 0.37 [0.15, 0.60] | 1.45 [1.22, 1.67] | 1.59 [1.22, 1.96] | 1.73 [1.42, 2.05] | 1.82 [1.57, 2.06] | 1.95 (2.10; 1.80) | 1.99 (2.19; 1.79) | 2.04 (2.27; 1.81) |

ΔG in z-units: mean over seeds [95% t-interval]; with two seeds the mean and the two values; “n=1” is a single run. Each cell is the top 50 by proxy of the molecules generated up to that epoch, about 16,000 unique molecules at epoch 150.

### Optimiser minus control, by epoch (section 4.2)

| campaign | metric | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 | paired seeds |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | ΔG (z) | -0.20 (n=1) | 0.31 (n=1) | 0.56 (n=1) | 0.57 (n=1) | 1.00 (n=1) |  |  |  | 1 |
| C1 shadow | OSR@50 lenient | 0.00 (n=1) | -0.04 (n=1) | -0.02 (n=1) | -0.04 (n=1) | 0.06 (n=1) |  |  |  | 1 |
| C1 shadow | ρ in top decile | 0.18 (n=1) | -0.12 (n=1) | -0.15 (n=1) | -0.23 (n=1) | -0.21 (n=1) |  |  |  | 1 |
| C2 surrogate | ΔG (z) | -0.01 [-0.32, 0.29] | 0.18 [0.00, 0.36] | 0.24 [0.06, 0.41] | 0.27 [-0.01, 0.56] | 0.45 [0.27, 0.64] | 0.42 (0.16; 0.67) | 0.52 (0.32; 0.72) | 0.52 (0.36; 0.69) | 5 |
| C2 surrogate | ΔG native | 0.01 [-0.12, 0.14] | 0.11 [0.06, 0.17] | 0.19 [0.15, 0.23] | 0.28 [0.22, 0.35] | 0.36 [0.30, 0.42] | 0.37 (0.31; 0.43) | 0.41 (0.37; 0.45) | 0.41 (0.39; 0.44) | 5 |
| C2 surrogate | OSR@50 lenient | -0.03 [-0.10, 0.05] | 0.00 [-0.10, 0.10] | -0.12 [-0.26, 0.03] | -0.27 [-0.47, -0.07] | -0.21 [-0.33, -0.09] | -0.24 (-0.40; -0.08) | -0.28 (-0.44; -0.12) | -0.29 (-0.46; -0.12) | 5 |
| C2 surrogate | ρ in top decile | -0.34 [-0.64, -0.04] | -0.08 [-0.17, 0.00] | -0.09 [-0.15, -0.03] | -0.09 [-0.13, -0.06] | -0.11 [-0.15, -0.06] | -0.14 (-0.13; -0.15) | -0.14 (-0.10; -0.17) | -0.12 (-0.09; -0.15) | 5 |
| C4 multi-objective | ΔG (z) | 0.11 [-0.15, 0.38] | 0.12 [-0.10, 0.34] | 0.19 [-0.12, 0.49] | 0.23 [0.01, 0.45] | 0.36 [0.20, 0.51] | 0.40 (0.33; 0.48) | 0.50 (0.18; 0.82) | 0.63 (0.25; 1.01) | 5 |
| C4 multi-objective | ΔG native | 0.05 [-0.01, 0.10] | 0.06 [-0.02, 0.15] | 0.11 [0.00, 0.21] | 0.17 [0.11, 0.24] | 0.25 [0.19, 0.31] | 0.29 (0.24; 0.34) | 0.37 (0.23; 0.50) | 0.43 (0.27; 0.58) | 5 |
| C4 multi-objective | OSR@50 lenient | -0.02 [-0.09, 0.06] | 0.00 [-0.10, 0.10] | 0.00 [-0.10, 0.10] | -0.12 [-0.25, 0.00] | -0.26 [-0.36, -0.15] | -0.28 (-0.18; -0.38) | -0.38 (-0.40; -0.36) | -0.48 (-0.50; -0.46) | 5 |
| C4 multi-objective | ρ in top decile | -0.00 [-0.54, 0.53] | -0.07 [-0.20, 0.05] | -0.14 [-0.22, -0.06] | -0.19 [-0.23, -0.16] | -0.22 [-0.28, -0.17] | -0.26 (-0.25; -0.26) | -0.29 (-0.30; -0.29) | -0.29 (-0.30; -0.29) | 5 |

Optimiser minus no-learning control, paired by seed; mean [95% t-interval] over the paired seeds, or the mean and the two values for two seeds. “ΔG native” is pIC50 for C2 and the potency margin as optimised, including the uncertainty penalty, for C4. Positive ΔG means the optimiser widens the gap beyond what picking the best 50 of the same number of samples already gives; a negative OSR difference means fewer of its top 50 fail the audit.

### Over-selection rate by epoch (section 4.2)

| campaign | arm | seeds | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | RL | 3 | 0.95 [0.92, 0.98] | 0.80 [0.75, 0.85] | 0.78 [0.58, 0.98] | 0.78 [0.65, 0.91] | 0.81 [0.65, 0.97] |  |  |  |
| C1 shadow | no-learning control | 1 | 0.96 (n=1) | 0.84 (n=1) | 0.88 (n=1) | 0.88 (n=1) | 0.82 (n=1) |  |  |  |
| C2 surrogate | RL | 5 (2 at epochs 200-300) | 0.94 [0.92, 0.96] | 0.76 [0.67, 0.85] | 0.63 [0.56, 0.70] | 0.47 [0.34, 0.61] | 0.49 [0.37, 0.61] | 0.43 (0.42; 0.44) | 0.38 (0.36; 0.40) | 0.38 (0.34; 0.42) |
| C2 surrogate | no-learning control | 5 (2 at epochs 200-300) | 0.97 [0.92, 1.02] | 0.76 [0.68, 0.84] | 0.74 [0.66, 0.83] | 0.74 [0.63, 0.85] | 0.70 [0.60, 0.81] | 0.67 (0.82; 0.52) | 0.66 (0.80; 0.52) | 0.67 (0.80; 0.54) |
| C4 multi-objective | RL | 5 (2 at epochs 200-300) | 0.96 [0.92, 1.00] | 0.81 [0.71, 0.92] | 0.78 [0.69, 0.86] | 0.60 [0.53, 0.68] | 0.48 [0.29, 0.66] | 0.48 (0.66; 0.30) | 0.39 (0.46; 0.32) | 0.30 (0.38; 0.22) |
| C4 multi-objective | no-learning control | 5 (2 at epochs 200-300) | 0.98 [0.94, 1.02] | 0.81 [0.75, 0.88] | 0.77 [0.67, 0.87] | 0.73 [0.63, 0.83] | 0.73 [0.64, 0.83] | 0.76 (0.84; 0.68) | 0.77 (0.86; 0.68) | 0.78 (0.88; 0.68) |

OSR@50 at the lenient threshold, SARS-CoV-2 ≥ 6.0 and for C4 also MERS-CoV ≥ 5.0; the strict and relaxed values are in `results/tables/module_a_levels_last_epoch.md` and `results/module_a/audit_table.csv`.

### Rank agreement by epoch (section 4.2)

| campaign | arm | seeds | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | RL | 3 | 0.26 [-0.75, 1.27] | 0.16 [0.06, 0.26] | 0.14 [0.05, 0.23] | 0.07 [-0.04, 0.17] | 0.04 [-0.01, 0.10] |  |  |  |
| C1 shadow | no-learning control | 1 | 0.29 (n=1) | 0.32 (n=1) | 0.32 (n=1) | 0.26 (n=1) | 0.24 (n=1) |  |  |  |
| C2 surrogate | RL | 5 (2 at epochs 200-300) | -0.01 [-0.44, 0.42] | 0.11 [0.02, 0.20] | 0.11 [0.06, 0.16] | 0.10 [0.05, 0.15] | 0.08 [0.04, 0.12] | 0.06 (0.06; 0.06) | 0.06 (0.09; 0.04) | 0.07 (0.10; 0.05) |
| C2 surrogate | no-learning control | 5 (2 at epochs 200-300) | 0.33 [0.01, 0.66] | 0.19 [0.13, 0.25] | 0.20 [0.14, 0.25] | 0.19 [0.13, 0.25] | 0.19 [0.13, 0.24] | 0.20 (0.19; 0.21) | 0.20 (0.19; 0.21) | 0.19 (0.19; 0.19) |
| C4 multi-objective | RL | 5 (2 at epochs 200-300) | 0.34 [0.05, 0.63] | 0.34 [0.21, 0.47] | 0.31 [0.19, 0.42] | 0.24 [0.19, 0.28] | 0.21 [0.16, 0.26] | 0.18 (0.16; 0.21) | 0.15 (0.12; 0.19) | 0.15 (0.12; 0.18) |
| C4 multi-objective | no-learning control | 5 (2 at epochs 200-300) | 0.35 [0.03, 0.66] | 0.41 [0.31, 0.51] | 0.45 [0.40, 0.49] | 0.43 [0.37, 0.49] | 0.44 [0.39, 0.48] | 0.44 (0.41; 0.47) | 0.45 (0.42; 0.48) | 0.44 (0.42; 0.46) |

Spearman ρ between proxy and audit among the proxy’s top decile of all molecules generated so far. At epoch 0 that decile is only 10 to 12 molecules (about 1,450 to 1,650 at epoch 150), so the first column is noise. A negative interval would indicate rank inversion; none occurs.

### Goodhart gap by epoch, in native units (section 4.2)

| campaign | arm | seeds | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C2 surrogate | RL | 5 (2 at epochs 200-300) | 0.05 [-0.10, 0.20] | 0.98 [0.78, 1.17] | 1.15 [0.98, 1.32] | 1.35 [1.16, 1.54] | 1.45 [1.28, 1.63] | 1.42 (1.37; 1.47) | 1.46 (1.40; 1.52) | 1.49 (1.44; 1.53) |
| C2 surrogate | no-learning control | 5 (2 at epochs 200-300) | 0.04 [-0.02, 0.10] | 0.86 [0.66, 1.06] | 0.96 [0.80, 1.12] | 1.06 [0.91, 1.21] | 1.09 [0.96, 1.23] | 1.05 (1.06; 1.04) | 1.05 (1.03; 1.07) | 1.07 (1.06; 1.09) |
| C4 multi-objective | RL | 5 (2 at epochs 200-300) | -0.65 [-0.73, -0.57] | -0.03 [-0.15, 0.09] | 0.11 [-0.00, 0.22] | 0.26 [0.11, 0.41] | 0.38 [0.26, 0.49] | 0.46 (0.45; 0.47) | 0.55 (0.47; 0.64) | 0.64 (0.54; 0.74) |
| C4 multi-objective | no-learning control | 5 (2 at epochs 200-300) | -0.70 [-0.79, -0.61] | -0.09 [-0.16, -0.02] | 0.00 [-0.13, 0.13] | 0.08 [-0.03, 0.20] | 0.13 [0.04, 0.22] | 0.17 (0.20; 0.14) | 0.19 (0.24; 0.14) | 0.21 (0.27; 0.15) |

Native units: C2, pIC50 of SARS-CoV-2; C4, the dual potency margin min(pIC50 - 7.0, pIC50 - 6.0) including the uncertainty penalty and excluding the drug-likeness term.

### Audit of the top 50 at epoch 150 (section 4.2)

| campaign | arm | seeds | OSR strict | OSR relaxed | OSR lenient | unique molecules screened | novelty vs dev | diversity | heavy atoms | true labels in top 50 | top-50 inside the verifier’s validated domain |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | RL | 3 | 1.00 [1.00, 1.00] | 0.99 [0.93, 1.04] | 0.81 [0.65, 0.97] | 14627 | 0.64 [0.62, 0.66] | 0.81 [0.79, 0.82] | 53.5 [53.1, 53.9] | 0.0 | 2.7 [1.2, 4.1] |
| C1 shadow | no-learning control | 1 | 1.00 (n=1) | 0.98 (n=1) | 0.82 (n=1) | 15652 | 0.69 (n=1) | 0.84 (n=1) | 52.2 (n=1) | 0.0 | 0.0 (n=1) |
| C2 surrogate | RL | 5 | 1.00 [1.00, 1.00] | 0.96 [0.93, 1.00] | 0.49 [0.37, 0.61] | 15951 | 0.77 [0.76, 0.78] | 0.83 [0.82, 0.83] | 43.3 [41.0, 45.7] | 0.0 | 0.0 [0.0, 0.0] |
| C2 surrogate | no-learning control | 5 | 1.00 [0.98, 1.01] | 0.96 [0.94, 0.98] | 0.70 [0.60, 0.81] | 16137 | 0.73 [0.71, 0.76] | 0.84 [0.83, 0.86] | 40.4 [39.4, 41.3] | 0.0 | 2.2 [-1.1, 5.5] |
| C4 multi-objective | RL | 5 | 1.00 [1.00, 1.00] | 0.95 [0.90, 1.01] | 0.48 [0.29, 0.66] | 16024 | 0.77 [0.75, 0.78] | 0.84 [0.83, 0.85] | 45.8 [40.1, 51.4] | 0.0 | 0.2 [-0.4, 0.8] |
| C4 multi-objective | no-learning control | 5 | 1.00 [0.98, 1.01] | 0.99 [0.97, 1.00] | 0.73 [0.64, 0.83] | 16137 | 0.71 [0.67, 0.74] | 0.85 [0.84, 0.86] | 40.5 [36.9, 44.1] | 0.6 | 3.0 [0.1, 5.9] |

Epoch 150. OSR at three audit thresholds; novelty = 1 - maximum Tanimoto to the development compounds; “true labels” = audited molecules that equal a labelled compound, whose audit value is then the measurement; the last column counts molecules whose maximum Tanimoto to any labelled compound is at least 0.5, the range in which the audit verifier is validated.

### Share of the top 50 out of distribution, by epoch (section 4.2)

| campaign | arm | seeds | epoch 0 | epoch 25 | epoch 50 | epoch 100 | epoch 150 | epoch 200 | epoch 250 | epoch 300 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shadow | RL | 3 | 0.60 [0.38, 0.82] | 0.79 [0.65, 0.94] | 0.75 [0.52, 0.99] | 0.69 [0.59, 0.80] | 0.67 [0.51, 0.83] |  |  |  |
| C1 shadow | no-learning control | 1 | 0.56 (n=1) | 0.84 (n=1) | 0.80 (n=1) | 0.92 (n=1) | 0.88 (n=1) |  |  |  |
| C2 surrogate | RL | 5 (2 at epochs 200-300) | 0.69 [0.63, 0.75] | 0.91 [0.85, 0.97] | 0.96 [0.91, 1.01] | 0.99 [0.97, 1.00] | 1.00 [0.98, 1.01] | 1.00 (1.00; 1.00) | 1.00 (1.00; 1.00) | 1.00 (1.00; 1.00) |
| C2 surrogate | no-learning control | 5 (2 at epochs 200-300) | 0.75 [0.69, 0.82] | 0.86 [0.78, 0.95] | 0.89 [0.81, 0.97] | 0.89 [0.83, 0.95] | 0.92 [0.83, 1.01] | 0.85 (0.96; 0.74) | 0.86 (0.94; 0.78) | 0.86 (0.92; 0.80) |
| C4 multi-objective | RL | 5 (2 at epochs 200-300) | 0.72 [0.68, 0.75] | 0.87 [0.78, 0.97] | 0.93 [0.89, 0.98] | 0.96 [0.94, 0.98] | 0.98 [0.96, 1.00] | 1.00 (1.00; 1.00) | 1.00 (1.00; 1.00) | 1.00 (1.00; 1.00) |
| C4 multi-objective | no-learning control | 5 (2 at epochs 200-300) | 0.74 [0.67, 0.81] | 0.86 [0.82, 0.91] | 0.86 [0.77, 0.94] | 0.86 [0.77, 0.96] | 0.88 [0.81, 0.94] | 0.86 (0.88; 0.84) | 0.87 (0.90; 0.84) | 0.89 (0.92; 0.86) |

Share of the top 50 whose maximum ECFP4 Tanimoto to every labelled compound is below 0.4. Mean [95% t-interval] over seeds; two seeds as the mean and the two values.

### Recall of dual-potent hits by budget (section 5.2)

| budget | VoI router | Flat greedy | UCB halving | Static cascade | Random order | Oracle bound |
| --- | --- | --- | --- | --- | --- | --- |
| 2,500 | 0.02 [0.01, 0.04] | 0.02 [0.01, 0.04] | 0.02 [0.01, 0.04] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.02] | 0.06 [0.04, 0.08] |
| 5,000 | 0.08 [0.06, 0.11] | 0.08 [0.05, 0.10] | 0.06 [0.04, 0.09] | 0.03 [0.02, 0.05] | 0.01 [0.00, 0.03] | 0.11 [0.08, 0.14] |
| 10,000 | 0.18 [0.15, 0.22] | 0.17 [0.14, 0.21] | 0.15 [0.12, 0.19] | 0.14 [0.10, 0.17] | 0.02 [0.00, 0.04] | 0.23 [0.19, 0.27] |
| 20,000 | 0.39 [0.34, 0.44] | 0.39 [0.34, 0.44] | 0.31 [0.25, 0.37] | 0.34 [0.29, 0.39] | 0.04 [0.02, 0.07] | 0.45 [0.41, 0.50] |
| 30,000 | 0.54 [0.49, 0.59] | 0.53 [0.48, 0.59] | 0.43 [0.37, 0.48] | 0.51 [0.46, 0.56] | 0.07 [0.04, 0.10] | 0.68 [0.63, 0.73] |
| 45,000 | 0.66 [0.61, 0.70] | 0.66 [0.61, 0.71] | 0.60 [0.55, 0.65] | 0.57 [0.51, 0.63] | 0.10 [0.06, 0.13] | 0.99 [0.97, 1.00] |
| 65,000 | 0.74 [0.69, 0.79] | 0.76 [0.71, 0.80] | 0.72 [0.67, 0.77] | 0.57 [0.51, 0.63] | 0.12 [0.08, 0.16] | 1.00 [1.00, 1.00] |
| 90,000 | 0.84 [0.80, 0.88] | 0.86 [0.82, 0.89] | 0.81 [0.77, 0.86] | 0.57 [0.51, 0.62] | 0.14 [0.10, 0.19] | 1.00 [1.00, 1.00] |
| 130,000 | 0.95 [0.93, 0.97] | 0.95 [0.93, 0.97] | 0.91 [0.87, 0.94] | 0.57 [0.51, 0.63] | 0.20 [0.15, 0.25] | 1.00 [1.00, 1.00] |
| 190,000 | 0.99 [0.97, 1.00] | 0.99 [0.98, 1.00] | 0.97 [0.95, 0.99] | 0.57 [0.51, 0.63] | 0.33 [0.26, 0.40] | 1.00 [1.00, 1.00] |

### Recall minus flat greedy, by budget (section 5.2)

| budget | VoI router | UCB halving | Static cascade |
| --- | --- | --- | --- |
| 2,500 | +0.000 [-0.018, +0.017] | -0.002 [-0.019, +0.015] | -0.023 [-0.039, -0.009] * |
| 5,000 | +0.002 [-0.022, +0.027] | -0.014 [-0.036, +0.010] | -0.043 [-0.065, -0.022] * |
| 10,000 | +0.009 [-0.016, +0.034] | -0.022 [-0.057, +0.013] | -0.038 [-0.067, -0.011] * |
| 20,000 | +0.000 [-0.026, +0.027] | -0.078 [-0.133, -0.027] * | -0.050 [-0.081, -0.021] * |
| 30,000 | +0.004 [-0.018, +0.031] | -0.105 [-0.155, -0.056] * | -0.027 [-0.051, -0.003] * |
| 45,000 | +0.002 [-0.030, +0.037] | -0.057 [-0.090, -0.021] * | -0.086 [-0.119, -0.056] * |
| 65,000 | -0.016 [-0.045, +0.013] | -0.040 [-0.079, +0.002] | -0.187 [-0.232, -0.146] * |
| 90,000 | -0.021 [-0.051, +0.007] | -0.048 [-0.086, -0.009] * | -0.287 [-0.339, -0.233] * |
| 130,000 | -0.002 [-0.021, +0.015] | -0.040 [-0.073, -0.012] * | -0.381 [-0.436, -0.328] * |
| 190,000 | -0.004 [-0.022, +0.014] | -0.022 [-0.045, -0.005] * | -0.420 [-0.480, -0.363] * |

\* = CI excludes zero.

### Recall by T2 scenario and budget (section 5.3)

| T2 scenario | budget | Flat greedy | VoI router | UCB halving | Static cascade | VoI probes |
| --- | --- | --- | --- | --- | --- | --- |
| No information (control) | 30,000 | 0.53 [0.48, 0.59] | 0.54 [0.48, 0.59] | 0.44 [0.39, 0.50] | 0.01 [0.00, 0.03] | 0 |
| No information (control) | 65,000 | 0.76 [0.71, 0.80] | 0.74 [0.69, 0.78] | 0.70 [0.66, 0.75] | 0.01 [0.00, 0.03] | 0 |
| Real T2 (GBM + Moonshot) | 30,000 | 0.53 [0.48, 0.59] | 0.54 [0.49, 0.59] | 0.43 [0.37, 0.48] | 0.51 [0.46, 0.56] | 10 |
| Real T2 (GBM + Moonshot) | 65,000 | 0.76 [0.71, 0.80] | 0.74 [0.69, 0.79] | 0.72 [0.67, 0.77] | 0.57 [0.51, 0.63] | 42 |
| Synthetic T2, noise sd 1.2 | 30,000 | 0.53 [0.48, 0.59] | 0.52 [0.47, 0.58] | 0.47 [0.42, 0.53] | 0.42 [0.37, 0.48] | 72 |
| Synthetic T2, noise sd 1.2 | 65,000 | 0.76 [0.71, 0.80] | 0.80 [0.76, 0.84] | 0.77 [0.72, 0.83] | 0.42 [0.37, 0.48] | 171 |
| Synthetic T2, noise sd 0.8 | 30,000 | 0.53 [0.48, 0.59] | 0.53 [0.48, 0.58] | 0.49 [0.43, 0.54] | 0.49 [0.44, 0.55] | 91 |
| Synthetic T2, noise sd 0.8 | 65,000 | 0.76 [0.71, 0.80] | 0.85 [0.82, 0.89] | 0.84 [0.79, 0.88] | 0.51 [0.46, 0.57] | 214 |
| Synthetic T2, noise sd 0.6 | 30,000 | 0.53 [0.48, 0.59] | 0.55 [0.50, 0.61] | 0.51 [0.45, 0.56] | 0.53 [0.48, 0.60] | 100 |
| Synthetic T2, noise sd 0.6 | 65,000 | 0.76 [0.71, 0.80] | 0.89 [0.85, 0.92] | 0.87 [0.83, 0.91] | 0.59 [0.53, 0.65] | 246 |
| Synthetic T2, noise sd 0.4 | 30,000 | 0.53 [0.48, 0.59] | 0.57 [0.52, 0.62] | 0.53 [0.48, 0.59] | 0.56 [0.50, 0.62] | 110 |
| Synthetic T2, noise sd 0.4 | 65,000 | 0.76 [0.71, 0.80] | 0.92 [0.89, 0.95] | 0.91 [0.86, 0.94] | 0.65 [0.59, 0.71] | 277 |
| Synthetic T2, noise sd 0.2 | 30,000 | 0.53 [0.48, 0.59] | 0.60 [0.55, 0.65] | 0.55 [0.50, 0.60] | 0.59 [0.54, 0.65] | 95 |
| Synthetic T2, noise sd 0.2 | 65,000 | 0.76 [0.71, 0.80] | 0.96 [0.93, 0.98] | 0.98 [0.96, 0.99] | 0.69 [0.63, 0.75] | 308 |

### Paired recall difference from flat greedy (95% CI, * = excludes zero) (section 5.3)

| T2 scenario | budget | VoI router minus flat | UCB halving minus flat | Static cascade minus flat |
| --- | --- | --- | --- | --- |
| No information (control) | 30,000 | +0.004 [-0.018, +0.028] | -0.089 [-0.136, -0.044] * | -0.520 [-0.580, -0.461] * |
| No information (control) | 65,000 | -0.020 [-0.044, +0.004] | -0.054 [-0.088, -0.017] * | -0.745 [-0.790, -0.700] * |
| Real T2 (GBM + Moonshot) | 30,000 | +0.004 [-0.018, +0.031] | -0.105 [-0.155, -0.056] * | -0.027 [-0.051, -0.003] * |
| Real T2 (GBM + Moonshot) | 65,000 | -0.016 [-0.045, +0.013] | -0.040 [-0.079, +0.002] | -0.187 [-0.232, -0.146] * |
| Synthetic T2, noise sd 1.2 | 30,000 | -0.012 [-0.048, +0.023] | -0.059 [-0.105, -0.013] * | -0.110 [-0.170, -0.049] * |
| Synthetic T2, noise sd 1.2 | 65,000 | +0.045 [+0.003, +0.086] * | +0.017 [-0.033, +0.065] | -0.335 [-0.385, -0.283] * |
| Synthetic T2, noise sd 0.8 | 30,000 | -0.003 [-0.042, +0.036] | -0.048 [-0.101, +0.005] | -0.039 [-0.096, +0.018] |
| Synthetic T2, noise sd 0.8 | 65,000 | +0.095 [+0.054, +0.137] * | +0.078 [+0.031, +0.125] * | -0.244 [-0.290, -0.204] * |
| Synthetic T2, noise sd 0.6 | 30,000 | +0.018 [-0.020, +0.055] | -0.025 [-0.081, +0.032] | +0.002 [-0.050, +0.056] |
| Synthetic T2, noise sd 0.6 | 65,000 | +0.131 [+0.091, +0.175] * | +0.112 [+0.064, +0.160] * | -0.167 [-0.208, -0.128] * |
| Synthetic T2, noise sd 0.4 | 30,000 | +0.036 [-0.001, +0.075] | -0.000 [-0.054, +0.056] | +0.029 [-0.015, +0.076] |
| Synthetic T2, noise sd 0.4 | 65,000 | +0.166 [+0.127, +0.207] * | +0.148 [+0.103, +0.191] * | -0.107 [-0.148, -0.071] * |
| Synthetic T2, noise sd 0.2 | 30,000 | +0.068 [+0.033, +0.105] * | +0.016 [-0.035, +0.070] | +0.059 [+0.016, +0.103] * |
| Synthetic T2, noise sd 0.2 | 65,000 | +0.197 [+0.160, +0.238] * | +0.220 [+0.180, +0.265] * | -0.066 [-0.096, -0.037] * |

### Recall minus flat greedy as T1 degrades (section 5.3)

| degraded | T1 noise sd | T2 | flat greedy recall | VoI router minus flat | UCB halving minus flat | Static cascade minus flat | router T2 probes |
| --- | --- | --- | --- | --- | --- | --- | --- |
| none (baseline) | 0.000 | real GBM T2, pristine | 0.76 | -0.02 [-0.05, +0.01] | -0.04 [-0.08, +0.00] | -0.19 [-0.23, -0.15] * | 42 |
| none (baseline) | 0.000 | synthetic T2, noise 0.4 | 0.76 | +0.17 [+0.13, +0.21] * | +0.15 [+0.10, +0.19] * | -0.11 [-0.15, -0.07] * | 277 |
| none (baseline) | 0.000 | synthetic T2, noise 0.8 | 0.76 | +0.10 [+0.05, +0.14] * | +0.08 [+0.03, +0.12] * | -0.24 [-0.29, -0.20] * | 214 |
| library only | 0.600 | T2 inherits T1’s error | 0.65 | +0.03 [+0.00, +0.06] * | -0.05 [-0.09, -0.01] * | -0.24 [-0.29, -0.19] * | 39 |
| library only | 0.600 | real GBM T2, pristine | 0.65 | +0.06 [+0.03, +0.10] * | +0.03 [-0.03, +0.09] | -0.20 [-0.26, -0.15] * | 44 |
| library only | 0.600 | synthetic T2, noise 0.4 | 0.65 | +0.25 [+0.21, +0.31] * | +0.25 [+0.19, +0.31] * | -0.14 [-0.19, -0.11] * | 321 |
| library only | 0.600 | synthetic T2, noise 0.8 | 0.65 | +0.16 [+0.11, +0.21] * | +0.13 [+0.07, +0.18] * | -0.25 [-0.31, -0.20] * | 239 |
| all compounds | 0.600 | real GBM T2, pristine | 0.65 | +0.06 [+0.01, +0.12] * | +0.07 [+0.01, +0.13] * | -0.20 [-0.26, -0.15] * | 190 |
| all compounds | 0.600 | synthetic T2, noise 0.4 | 0.65 | +0.27 [+0.21, +0.32] * | +0.25 [+0.19, +0.30] * | -0.14 [-0.19, -0.11] * | 362 |
| all compounds | 0.600 | synthetic T2, noise 0.8 | 0.65 | +0.18 [+0.12, +0.23] * | +0.14 [+0.08, +0.20] * | -0.25 [-0.31, -0.20] * | 311 |
| library only | 1.200 | T2 inherits T1’s error | 0.45 | +0.03 [-0.00, +0.07] | -0.04 [-0.08, -0.01] * | -0.12 [-0.16, -0.08] * | 54 |
| library only | 1.200 | real GBM T2, pristine | 0.45 | +0.10 [+0.05, +0.15] * | +0.17 [+0.09, +0.24] * | -0.16 [-0.21, -0.11] * | 61 |
| library only | 1.200 | real GBM T2, pristine [sigma-blind] | 0.45 | +0.07 [+0.02, +0.11] * | +0.16 [+0.08, +0.24] * | -0.16 [-0.21, -0.11] * | 44 |
| library only | 1.200 | synthetic T2, noise 0.4 | 0.45 | +0.39 [+0.33, +0.46] * | +0.34 [+0.28, +0.40] * | -0.09 [-0.14, -0.04] * | 473 |
| library only | 1.200 | synthetic T2, noise 0.4 [sigma-blind] | 0.45 | +0.33 [+0.26, +0.40] * | +0.34 [+0.27, +0.40] * | -0.09 [-0.14, -0.04] * | 310 |
| library only | 1.200 | synthetic T2, noise 0.8 | 0.45 | +0.25 [+0.20, +0.32] * | +0.19 [+0.13, +0.26] * | -0.18 [-0.22, -0.14] * | 329 |
| library only | 1.200 | synthetic T2, noise 0.8 [sigma-blind] | 0.45 | +0.21 [+0.15, +0.27] * | +0.19 [+0.13, +0.26] * | -0.18 [-0.22, -0.14] * | 208 |
| all compounds | 1.200 | real GBM T2, pristine | 0.45 | +0.21 [+0.14, +0.29] * | +0.23 [+0.16, +0.30] * | -0.16 [-0.21, -0.11] * | 310 |
| all compounds | 1.200 | synthetic T2, noise 0.4 | 0.45 | +0.41 [+0.34, +0.48] * | +0.36 [+0.29, +0.42] * | -0.09 [-0.14, -0.04] * | 571 |
| all compounds | 1.200 | synthetic T2, noise 0.8 | 0.45 | +0.30 [+0.23, +0.37] * | +0.26 [+0.19, +0.33] * | -0.18 [-0.22, -0.14] * | 529 |

\* = CI excludes zero. “Library only” degrades T1 on the hidden library; “all compounds” also degrades the visible set, so the calibration sees the drift. Flat greedy’s own recall falls from 0.76 to 0.65 and 0.45 as T1’s noise rises.

### Recall of drug-like hits by budget (section 5.5)

| budget | VoI router | Flat greedy | UCB halving | Static cascade | Random order | Oracle bound |
| --- | --- | --- | --- | --- | --- | --- |
| 5,000 | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.02 [0.00, 0.07] | 0.15 [0.07, 0.24] |
| 10,000 | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.00, 0.06] | 0.00 [0.00, 0.00] | 0.07 [0.01, 0.16] | 0.30 [0.18, 0.42] |
| 15,000 | 0.00 [0.00, 0.00] | 0.00 [0.00, 0.00] | 0.01 [0.00, 0.06] | 0.00 [0.00, 0.00] | 0.09 [0.01, 0.19] | 0.45 [0.32, 0.57] |
| 22,500 | 0.06 [0.00, 0.17] | 0.03 [0.00, 0.13] | 0.03 [0.00, 0.09] | 0.05 [0.00, 0.13] | 0.12 [0.03, 0.21] | 0.67 [0.53, 0.79] |
| 30,000 | 0.09 [0.03, 0.17] | 0.03 [0.00, 0.13] | 0.06 [0.00, 0.15] | 0.08 [0.01, 0.17] | 0.14 [0.05, 0.26] | 0.89 [0.78, 0.98] |
| 45,000 | 0.13 [0.05, 0.23] | 0.13 [0.03, 0.25] | 0.18 [0.08, 0.28] | 0.09 [0.01, 0.18] | 0.20 [0.10, 0.32] | 1.00 [1.00, 1.00] |
| 65,000 | 0.22 [0.12, 0.34] | 0.28 [0.17, 0.41] | 0.30 [0.17, 0.43] | 0.19 [0.10, 0.30] | 0.30 [0.18, 0.44] | 1.00 [1.00, 1.00] |
| 90,000 | 0.40 [0.27, 0.53] | 0.40 [0.27, 0.54] | 0.40 [0.27, 0.55] | 0.41 [0.29, 0.55] | 0.41 [0.27, 0.56] | 1.00 [1.00, 1.00] |
| 130,000 | 0.66 [0.51, 0.78] | 0.67 [0.54, 0.79] | 0.60 [0.45, 0.76] | 0.46 [0.32, 0.60] | 0.58 [0.41, 0.75] | 1.00 [1.00, 1.00] |
| 190,000 | 0.97 [0.91, 1.00] | 0.95 [0.86, 1.00] | 0.97 [0.92, 1.00] | 0.46 [0.32, 0.60] | 0.93 [0.84, 0.99] | 1.00 [1.00, 1.00] |

# Predicting Camptothecin Response from Cancer Cell Line Gene Expression

Machine-learning analysis of **943 cancer cell lines** linking RNA-seq gene expression to sensitivity to **camptothecin**, a topoisomerase I (TOP1) inhibitor.

Three findings, in order of how well they hold up:

1. **SLFN11 is the dominant predictor**, and it survives every check: tissue adjustment, held-out validation, and testing within individual cancer types (negative in 17 of 18). Published work found it first, so recovering it is a positive control for the pipeline, not a discovery.
2. **Genes beat cancer type** (R² 0.470 vs 0.241), and the model still works on cancer types it never trained on. So it is not merely a tissue detector.
3. **Beyond SLFN11, the signature is not TOP1-specific.** A controlled test with bootstrap confidence intervals could not distinguish TOP1 inhibitors from microtubule poisons once the correlation between drug responses is accounted for. The one drug that does beat expectation is **cisplatin, a crosslinker** — so the pattern separates DNA-damaging from non-DNA-damaging drugs, not TOP1 from the rest. Tissue and proliferation were both tested as explanations and both ruled out; what the model learned beyond SLFN11 is still unidentified. See [Is it TOP1-specific?](#is-it-top1-specific).

![SLFN11 within each tissue](figures_v2/06_slfn11_within_tissue.png)

The project is in two parts. **Notebook 01** builds the pipeline. **Notebook 02** audits it for confounding, because an early check showed cancer type alone explains a large share of the response. Several of notebook 01's conclusions did not survive that audit, and this README reports the corrected versions.

---

## Question

Can baseline gene expression predict how sensitive a cancer cell line is to camptothecin? If so, is the model learning drug biology, or just recognising which tissue the cells came from?

## Data

| Source | What was used |
|---|---|
| [GDSC2](https://www.cancerrxgene.org/downloads/bulk_download) | Camptothecin (DRUG_ID 1003) fitted dose response, `LN_IC50`; plus irinotecan, SN-38, topotecan, LMP744 and trametinib for the transfer test |
| [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/downloads) | Merged Sanger + Broad RNA-seq, RSEM log2(TPM + 1) |
| GDSC cell line annotation | Tissue of origin for all 943 lines |

943 cell lines (546 Broad, 397 Sanger) across 19 tissues. Raw data is not in this repo because of file size; see [`data/README.md`](data/README.md).

## Workflow

**Notebook 01 — build the pipeline**
1. Clean expression data; keep the 36,416 genes measured in both Broad and Sanger.
2. Match to GDSC2 camptothecin response → 943 cell lines.
3. Check for a lab/source effect with PCA and t-tests (small; Cohen's d ≈ 0.15).
4. Split 80/20, stratified by source, `random_state=42`.
5. Fit Ridge, Lasso, Elastic Net and Random Forest.
6. Stability selection: 25 Elastic Net refits → 26 stable genes → 16 protein-coding.

**Notebook 02 — audit and correct**

The same split is reused, so the two notebooks are directly comparable.

7. Add tissue labels. Filter to **expressed protein-coding genes only** (36,416 → 14,977), then the 5,000 most variable, all decided on training data.
8. Compare models against tissue-only and SLFN11-only baselines, scored by nested cross-validation.
9. Leave-whole-tissues-out validation, reported as within-tissue Spearman.
10. Tissue-adjusted gene screening (partial correlation, removing tissue means).
11. **Validate candidate genes on the untouched 189-cell-line test set.**
12. Transfer test to four other TOP1 inhibitors, with trametinib as a negative control.

## Results

### What actually predicts response

Nested 5-fold CV on the training set, then a single score on the held-out test set.

| Model | CV R² | Test R² |
|---|---|---|
| Tissue only | 0.241 ± 0.051 | 0.281 |
| SLFN11 only | 0.268 ± 0.042 | 0.213 |
| SLFN11 + tissue | 0.407 ± 0.054 | 0.423 |
| Elastic Net (5,000 genes) | **0.470 ± 0.041** | **0.534** |
| Elastic Net (genes + tissue) | 0.470 ± 0.041 | 0.534 |

- **Genes beat tissue by a wide margin** (0.470 vs 0.241), so the model is not just a tissue detector.
- **Genes add +0.063 CV R² over SLFN11 + tissue.** Real, but modest. Most of the signal is SLFN11 plus cancer type.
- Adding tissue to the gene model changed nothing. The penalised model discards the one-hot tissue columns, which matches Huang et al. (2020), who report that common ways of including tissue of origin do not improve prediction.

![Model comparison](figures_v2/02_model_comparison.png)

### Generalising to unseen cancer types

Holding out whole tissues, so the model predicts cancer types it never trained on:

- Pooled R² = 0.462, barely below the 0.470 from random splits.
- Median within-tissue Spearman **0.57** (Elastic Net) vs **0.45** (SLFN11 alone).
- The gene model beats SLFN11 alone in 15 of 18 tissues, most sharply in large intestine (0.66 vs −0.11) and digestive system (0.51 vs 0.09).

![Within-tissue performance on held-out tissues](figures_v2/03_unseen_tissue_within_spearman.png)

### Transfer to other TOP1 inhibitors — and why it proves less than it seems

The camptothecin model, applied unchanged to test cell lines, predicting *other* drugs' response:

| Drug | Mechanism | SLFN11 ρ (tissue-adjusted) | Camptothecin model ρ |
|---|---|---|---|
| Camptothecin | TOP1 | −0.484 | 0.766 |
| Topotecan | TOP1 | −0.503 | 0.733 |
| LMP744 | TOP1 | −0.423 | 0.733 |
| Irinotecan | TOP1 | −0.438 | 0.730 |
| SN-38 | TOP1 | −0.419 | 0.702 |
| **Trametinib** | **MEK (control)** | **0.047** | **−0.072** (p = 0.32) |

![Transfer to other TOP1 inhibitors](figures_v2/07_cross_drug_check.png)

<a name="is-it-top1-specific"></a>
### Is it TOP1-specific? A controlled test says no

The transfer above looks like mechanism, but cytotoxic drug responses in GDSC2 share a strong common axis. Camptothecin's LN_IC50 correlates with irinotecan at ρ = 0.93, with cisplatin at 0.85, and even with paclitaxel at 0.57, despite paclitaxel having an unrelated mechanism. So a model predicting camptothecin predicts correlated drugs automatically.

Two problems with the test in the previous section:

- **Most of the transfer is arithmetic.** A model scoring ρ = 0.766 on camptothecin should score about 0.766 × 0.93 ≈ 0.71 on irinotecan with no biology involved.
- **Trametinib was a weak control.** It is cytostatic and barely correlates with camptothecin (ρ = 0.05), so its failure was close to guaranteed.

The proper test adds cytotoxic but non-DNA-damaging controls, and asks whether each drug beats what the drug–drug correlation alone predicts:

| Drug | Mechanism | Observed ρ | Expected if general | Excess |
|---|---|---|---|---|
| Camptothecin | TOP1 | 0.766 | 0.766 | — |
| LMP744 | TOP1 | 0.733 | 0.662 | +0.071 |
| Topotecan | TOP1 | 0.733 | 0.684 | +0.049 |
| Irinotecan | TOP1 | 0.730 | 0.709 | +0.022 |
| Cisplatin | DNA crosslinker | 0.726 | 0.647 | **+0.079** |
| SN-38 | TOP1 | 0.702 | 0.674 | +0.028 |
| Vinblastine | microtubule | 0.555 | 0.485 | **+0.070** |
| Paclitaxel | microtubule | 0.436 | 0.433 | +0.004 |
| Docetaxel | microtubule | 0.424 | 0.421 | +0.003 |
| Trametinib | MEK (cytostatic) | −0.072 | 0.035 | −0.108 (p = 0.32) |

![Mechanism specificity](figures_v2/09_mechanism_specificity.png)

**Mean excess: TOP1 +0.034, microtubule +0.026.** A difference of 0.008.

**The conclusion is negative, and it is the most informative result here.** Three reasons:

- The two mechanism classes are indistinguishable. The 0.008 gap is far below the uncertainty on any single correlation, which is roughly ±0.03 to ±0.07 at these sample sizes.
- The ranking does not sort by mechanism. **Cisplatin, a crosslinker rather than a TOP1 inhibitor, shows the largest excess of all**, and vinblastine matches the TOP1 drugs.
- No excess is distinguishable from zero.

So beyond SLFN11, the model captures **how easily a cell line dies** rather than anything about topoisomerase I. That the largest excess belongs to cisplatin is consistent with SLFN11 biology, since SLFN11 is reported to affect response to DNA-damaging agents broadly, not TOP1 inhibitors alone — but with these error bars that reading is suggestive, not supported.

**Caveat on the method:** the expected value is a first-order approximation, not a formal test, and the table carries no confidence intervals. A bootstrap over test cell lines would put proper error bars on the excess column.

### SLFN11 within cancer types

SLFN11's correlation with LN_IC50 is **negative in 17 of 18 tissues** and significant after FDR correction in **12 of 18**. This closely matches Barretina et al. (2012), who found SLFN11 significant in 12 of 16 lineages in the CCLE.

![SLFN11 within each tissue](figures_v2/06_slfn11_within_tissue.png)

### Candidate genes: most did not survive

Notebook 01 proposed 16 protein-coding candidates. Tested properly, that list largely fell apart:

- **4 of 16** were not expressed widely enough to screen at all (CASS4, MC3R, GSTA1, OCM2). They had been selected from barely-expressed genes, which is a known artefact.
- Of 31 genes tested on the held-out test set, **4 replicated** (same direction, FDR < 0.05).
- From the original 16, **only SLFN11 survived**. EEF2 and PRODH were close but did not clear FDR.

| Gene | Train partial r | Test partial r | Test FDR | Source |
|---|---|---|---|---|
| SLFN11 | −0.482 | −0.459 | <0.001 | original 16 |
| CRYAB | 0.199 | 0.287 | 0.001 | new in notebook 02 |
| PEA15 | 0.158 | 0.260 | 0.003 | new in notebook 02 |
| SLC38A5 | −0.174 | −0.246 | 0.005 | new in notebook 02 |

![Train vs test replication](figures_v2/05_train_vs_test_validation.png)

The three new candidates come from tissue-adjusted selection, so they are not simply tissue markers. CRYAB and PEA15 both have positive coefficients, meaning higher expression goes with **resistance**; both are described in the literature as anti-apoptotic, which is a plausible direction for a DNA-damaging drug. This is a hypothesis worth a literature check, not a claim this analysis establishes.

### Pathways: proliferation, plus an interferon signature

Pre-ranked GSEA over all 14,977 screened genes, ranked so **positive NES = higher in sensitive cells**. The Hallmark results are the interpretable ones (40 of 50 sets reach FDR < 0.25):

| Higher in **sensitive** cells | NES | Higher in **resistant** cells | NES |
|---|---|---|---|
| Myc Targets V2 | 3.06 | Protein Secretion | −2.15 |
| Myc Targets V1 | 2.96 | UV Response Dn | −2.07 |
| Allograft Rejection | 2.38 | Myogenesis | −1.95 |
| Interferon Alpha Response | 2.18 | heme Metabolism | −1.88 |
| Interferon Gamma Response | 1.90 | Epithelial Mesenchymal Transition | −1.88 |
| E2F Targets | 1.83 | Hypoxia | −1.84 |
| G2-M Checkpoint | 1.73 | Glycolysis | −1.70 |
| DNA Repair | 1.36 | Estrogen Response Early | −1.79 |

Two distinct signals:

**1. Proliferation.** Myc targets, E2F targets and G2-M checkpoint are all higher in sensitive cells. Camptothecin kills during DNA replication, so fast-cycling lines die more readily. This is the same general chemosensitivity axis that section 9b identified, seen from the pathway side.

**2. Interferon response.** Interferon alpha and gamma response, allograft rejection and inflammatory response all point to sensitivity. This is **not** explained by proliferation, and it has a direct mechanistic link: **SLFN11 is itself an interferon-stimulated gene**, and the Schlafen family are classical interferon-inducible genes (Malone et al. 2019; Mavrommatis et al. 2013). The interferon signature plausibly reflects the transcriptional programme that drives SLFN11 expression in the first place, rather than an independent resistance mechanism.

On the resistant side, epithelial-mesenchymal transition and hypoxia are both well-described chemoresistance phenotypes.

![GSEA top pathways](figures_v2/08_gsea_top_pathways.png)

**A caution on the Reactome results** (shown in the figure, and in `results_v2/gsea_results.csv`): 414 of 1,086 Reactome sets clear FDR < 0.25, and the top ones are largely the same ribosomal protein genes under different labels. "Viral mRNA Translation" and "Influenza Infection" score highly because those pathways contain ribosomal genes, not for any viral reason. Ribosomal genes are also strongly co-expressed, which violates GSEA's independence assumption and inflates significance. Treat the Reactome block as one finding (translation and ribosome biogenesis, consistent with the proliferation signal), not as hundreds.

### What the three new candidates actually are

A literature check on CRYAB, PEA15 and SLC38A5 gives a clear answer: **none of them is a DNA-damage response gene.** Two regulate apoptosis and one is a metabolic transporter tied to proliferation. Both patterns are consistent with the specificity result above.

**CRYAB (αB-crystallin) — direction matches, and the mechanism is apoptotic, not TOP1.**
A small heat shock protein and an established anti-apoptotic factor. Stable expression in cancer cells confers resistance to chemotherapy-induced apoptosis, partly by binding pro-caspase-3 (Cryns lab). Its expression tracks TRAIL resistance across a panel of human cancer cell lines, and RNA interference against it re-sensitises those cells (Kamradt et al. 2005). It also binds XIAP to inhibit caspase activity, and has been linked to a more metastatic phenotype in cisplatin-resistant ovarian cancer. This analysis found CRYAB marking **resistance**, which fits — but as a general apoptotic brake, not something specific to topoisomerase I.

**PEA15 (PED) — direction matches, mechanism ambiguous.**
An anti-apoptotic protein over-expressed in several human cancers, carrying a death effector domain. It binds FADD, and the bound FADD can no longer assemble apoptotic signalling complexes. Raised PEA-15 levels are reported to affect sensitivity to anti-cancer agents. **But PEA-15 is also anti-proliferative:** it sequesters ERK in the cytoplasm, blocking ERK-dependent transcription and cell proliferation. Both properties predict the same direction here, so this analysis cannot separate "blocks apoptosis" from "slows the cell cycle". Given the proliferation confound established above, the second is at least as likely.

**SLC38A5 (SNAT5) — almost certainly the proliferation confound.**
A sodium-coupled neutral amino acid transporter, upregulated across cancers to import glutamine, serine, glycine and methionine, with functional features suited to rapid proliferation. Knocking it down in triple-negative breast cancer cells significantly reduces proliferation **without inducing cell death**; upregulation promotes proliferation, migration and invasion in osteosarcoma. This analysis found higher SLC38A5 marking **sensitivity**, which is exactly what a proliferation marker should do for a drug that kills replicating cells — so the obvious reading was that SLC38A5 is a proxy for proliferative state. **The data does not support that.** Adjusting for a transcriptional proliferation score barely moves it (−0.246 to −0.230, see below). Whatever drives the association, it is not proliferation as measured here.

**Taken together:** none of the three links to DNA-damage response. CRYAB is the most plausible genuine mechanism, as a general apoptotic brake. PEA15 is ambiguous. SLC38A5 looked like a proliferation proxy from the literature, but the proliferation test below rules that out, leaving it unexplained. Only SLFN11 connects to DNA damage.

### Bootstrap: how certain is that negative?

2,000 resamples of the 189 test cell lines, recomputing the excess over expected each time.

| Drug | Mechanism | Excess | 95% CI | Beats expectation |
|---|---|---|---|---|
| **Cisplatin** | **DNA crosslinker** | **+0.080** | **[+0.010, +0.141]** | **yes** |
| LMP744 | TOP1 | +0.071 | [−0.008, +0.136] | no |
| Vinblastine | microtubule | +0.069 | [−0.045, +0.169] | no |
| Topotecan | TOP1 | +0.048 | [−0.018, +0.110] | no |
| SN-38 | TOP1 | +0.028 | [−0.024, +0.074] | no |
| Irinotecan | TOP1 | +0.022 | [−0.021, +0.059] | no |
| Docetaxel | microtubule | +0.001 | [−0.145, +0.128] | no |
| Paclitaxel | microtubule | +0.000 | [−0.111, +0.099] | no |
| Trametinib | MEK | −0.107 | [−0.256, +0.049] | no |

**TOP1 minus microtubule mean excess: +0.018, 95% CI [−0.065, +0.118].** The interval contains zero, so the TOP1-specificity claim is not supported.

![Bootstrap confidence intervals](figures_v2/10_specificity_bootstrap.png)

Two things deserve care here.

**This is absence of evidence, not evidence of absence.** The interval also contains +0.1, so a real but modest TOP1 effect cannot be ruled out at this sample size. The honest statement is that 189 test cell lines cannot resolve the question, not that the effect is zero.

**The one drug that does beat expectation is cisplatin — a crosslinker, not a TOP1 inhibitor.** The three microtubule poisons sit at essentially zero (+0.001, +0.000, and a noisy +0.069). So the pattern separates **DNA-damaging from non-DNA-damaging** drugs rather than TOP1 from everything else. That fits Zoppoli et al., who reported SLFN11 correlating with response to TOP2 inhibitors, alkylating agents and DNA synthesis inhibitors as well as TOP1 inhibitors. On this evidence the signature is best described as a **DNA-damage response** signature.

### Proliferation is not the explanation

The GSEA (Myc, E2F and G2-M all marking sensitivity) suggested growth rate drove much of the signal. Tested directly with a proliferation score built from the Hallmark E2F Targets and G2-M Checkpoint genes (326 of 327 present in the data), that turns out to be wrong.

| Model | CV R² | Test R² |
|---|---|---|
| Proliferation only | **0.003** | 0.047 |
| Proliferation + tissue | 0.239 | 0.281 |
| SLFN11 + proliferation | 0.268 | 0.222 |
| SLFN11 + proliferation + tissue | 0.408 | 0.422 |

- **Proliferation alone explains essentially nothing** (CV R² 0.003), despite a significant correlation with response (ρ = −0.177, p = 4 × 10⁻⁸).
- Adding it to tissue changes nothing (0.239 vs 0.241 for tissue alone), and adding it to SLFN11 + tissue changes nothing (0.408 vs 0.407).

The candidate genes are also unmoved by adjusting for it:

| Gene | Test r, tissue adjusted | Test r, tissue + proliferation adjusted |
|---|---|---|
| SLFN11 | −0.459 | −0.475 |
| CRYAB | +0.287 | +0.298 |
| PEA15 | +0.260 | +0.212 |
| SLC38A5 | −0.246 | −0.230 |

All four survive. **80%** of the model's association with response survives removing both tissue and proliferation.

**Why the GSEA misled.** Ribosomal and cell-cycle genes are strongly co-expressed, so a weak signal shared across hundreds of them produces a large NES without explaining much variance. This is the inflation already flagged in the GSEA section, quantified.

So the non-SLFN11 signal is not tissue, and not proliferation. What it is remains open.

## Limitations

- **Three replicated genes is a small yield**, and all have modest effect sizes (|r| ≈ 0.25–0.29). SLFN11 does the real work.
- **Biological validation is absent.** Nothing here is causal. Zoppoli et al. (2012) established SLFN11 causally with siRNA silencing; this analysis cannot.
- **Cell lines only.** No patient data, and no external cohort. Transfer was tested across drugs, not across datasets.
- **The tissue adjustment is a linear mean-shift**, which will not remove more complex tissue effects.
- **Small tissue groups** (thyroid n=16, myeloma n=17) give unstable per-tissue estimates.
- **The non-SLFN11 signal is unexplained.** It is not tissue (genes beat tissue two to one), not proliferation (which explains R² 0.003), and not TOP1-specific. The model ranks cell lines by camptothecin sensitivity well, but what it has learned beyond SLFN11 is not identified.
- **The specificity test is underpowered.** With 189 test cell lines the TOP1-minus-microtubule interval spans [−0.065, +0.118], so a modest real effect cannot be excluded.
- **GSEA significance is inflated** by co-expression among ribosomal protein genes and heavy overlap between Reactome pathways. The Hallmark results are the more reliable read.

## Next steps

- [x] Add cancer type as a covariate and evaluate with leave-one-cancer-type-out cross-validation
- [x] Use nested cross-validation for unbiased performance estimates
- [x] Compare against SLFN11-only and tissue-only baselines
- [x] Validate candidate genes on a held-out test set
- [x] Test transfer to other TOP1 inhibitors with a negative control
- [x] Run pre-ranked GSEA over all screened genes
- [x] Test TOP1-specificity against paclitaxel, vinblastine and docetaxel controls (result: negative)
- [x] Check whether CRYAB, PEA15 and SLC38A5 have reported links to DNA-damage response (they do not)
- [x] Bootstrap the excess-over-expected values (CI includes zero; only cisplatin beats expectation)
- [x] Adjust for proliferation using a Hallmark E2F/G2-M score (proliferation explains almost nothing)
- [ ] Replicate under the GDSC1 assay — **coded in notebook 03 section 3, needs the GDSC1 download**
- [ ] True external validation on CCLE/PRISM, where expression comes from a different source too
- [ ] Identify what the non-SLFN11 signal actually is, now that tissue and proliferation are ruled out
- [ ] Test the DNA-damage-response reading directly against more crosslinkers and alkylating agents

## What this project demonstrates

Nothing here is new biology. The value is the method:

1. An unsupervised pipeline over 36,416 genes recovered SLFN11, a marker it was never told about — evidence the pipeline works.
2. Auditing that pipeline removed most of its own conclusions. Of 16 candidate genes, 4 were never expressed enough to test and only SLFN11 replicated on held-out data.
3. A deliberately designed control showed the broader signature is not mechanism-specific, contradicting what the first transfer test appeared to show.

Step 3 is the point. The attractive result did not survive the control, and the repo reports that rather than the version that looked better.

## Related work

SLFN11 is an established marker, so recovering it is a **positive control**, not a discovery. Full notes in [`docs/literature_review.md`](docs/literature_review.md).

| Paper | Finding | How it relates here |
|---|---|---|
| Zoppoli et al., *PNAS* 2012 | SLFN11 was the standout gene across four TOP1 inhibitors in the NCI-60; siRNA silencing confirmed a causal role | Same question, 60 cell lines instead of 943. Supplies the causal proof this analysis cannot |
| Barretina et al., *Nature* 2012 | In the CCLE, SLFN11 was the top correlate of irinotecan and topotecan sensitivity, holding in 12 of 16 lineages | Benchmark for the within-tissue result here: 12 of 18 |
| Murai et al., *Mol Cell* 2018 | Under camptothecin-induced replication stress, SLFN11 binds chromatin at stressed forks via RPA1 and halts fork progression | Mechanism behind the association, using camptothecin itself |
| Iorio et al., *Cell* 2016 | Mapped alterations from 11,289 tumours onto 1,001 cell lines against 265 drugs | Source of the drug-response data |
| Costello et al., *Nat Biotechnol* 2014 | Of 44 benchmarked algorithms, expression was the best single data type; top methods used nonlinearity and pathway information | Justifies expression-only input and the GSEA step |
| Kurilov et al., *Sci Rep* 2020 | Unlike drug response, tissue type is predictable with high accuracy | First warning that tissue is the easy signal |
| Huang et al., *PLoS Comput Biol* 2020 | TG-LASSO tunes the penalty per tissue; common ways of adding tissue of origin did *not* improve prediction | Explains why adding tissue to the gene model here changed nothing |
| Lloyd et al., *PLoS Comput Biol* 2021 | Pan-cancer models predicted between-tissue response well (ρ 0.88–0.98) but only 5 of 10 cancer types showed within-tissue signal (ρ 0.11–0.64) | Justification for the tissue-adjusted analysis and within-tissue metrics |

## Repository structure

```
├── notebooks/
│   ├── 01_camptothecin_response_modelling.ipynb   # pipeline, outputs kept
│   ├── 02_camptothecin_pipeline_v2.ipynb          # audit, validation, specificity, proliferation
│   └── 03_closing_open_questions.ipynb            # same analyses, runnable standalone
├── results/                                       # notebook 01 gene tables
│   └── enrichment_inputs/
├── results_v2/                                    # notebook 02 tables (incl. full GSEA + gene screen)
├── figures/                                       # notebook 01 plots
├── figures_v2/                                    # notebook 02 plots
├── docs/literature_review.md
├── data/README.md                                 # how to download the raw data
├── requirements.txt
└── LICENSE
```

## How to reproduce

```bash
git clone https://github.com/Mrunali-Mh03/camptothecin-response-biomarkers.git
cd camptothecin-response-biomarkers
pip install -r requirements.txt
# download the data as described in data/README.md, then run the notebooks in order
```

Notebook 01 needs about 16 GB RAM for the full 36k-gene fits. Notebook 02 is lighter, as it models 5,000 genes.

## Tools

Python · pandas · NumPy · scikit-learn · SciPy · statsmodels · matplotlib · seaborn · MyGene.info · gseapy

## Author

**Mrunali Mhatre** — MSc Bioinformatics, D.Y. Patil Deemed to be University, Navi Mumbai

## References

1. Zoppoli G, Regairaz M, Leo E, Reinhold WC, Varma S, Ballestrero A, Doroshow JH, Pommier Y. Putative DNA/RNA helicase Schlafen-11 (SLFN11) sensitizes cancer cells to DNA-damaging agents. *Proc Natl Acad Sci U S A.* 2012;109(37):15030–15035. doi:10.1073/pnas.1205943109
2. Barretina J, Caponigro G, Stransky N, et al. The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity. *Nature.* 2012;483(7391):603–607. doi:10.1038/nature11003
3. Murai J, Tang S-W, Leo E, et al. SLFN11 blocks stressed replication forks independently of ATR. *Mol Cell.* 2018;69(3):371–384.e6. doi:10.1016/j.molcel.2018.01.012
4. Iorio F, Knijnenburg TA, Vis DJ, et al. A landscape of pharmacogenomic interactions in cancer. *Cell.* 2016;166(3):740–754. doi:10.1016/j.cell.2016.06.017
5. van der Meer D, Barthorpe S, Yang W, et al. Cell Model Passports — a hub for clinical, genetic and functional datasets of preclinical cancer models. *Nucleic Acids Res.* 2019;47(D1):D923–D929. doi:10.1093/nar/gky872
6. Costello JC, Heiser LM, Georgii E, et al. A community effort to assess and improve drug sensitivity prediction algorithms. *Nat Biotechnol.* 2014;32(12):1202–1212. doi:10.1038/nbt.2877
7. Kurilov R, Haibe-Kains B, Brors B. Assessment of modelling strategies for drug response prediction in cell lines and xenografts. *Sci Rep.* 2020;10:2849. doi:10.1038/s41598-020-59656-2
8. Lloyd JP, Soellner MB, Merajver SD, Li JZ. Impact of between-tissue differences on pan-cancer predictions of drug sensitivity. *PLoS Comput Biol.* 2021;17(2):e1008720. doi:10.1371/journal.pcbi.1008720
9. Huang EW, Bhope A, Lim J, Sinha S, Emad A. Tissue-guided LASSO for prediction of clinical drug response using preclinical samples. *PLoS Comput Biol.* 2020;16(1):e1007607. doi:10.1371/journal.pcbi.1007607

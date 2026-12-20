# Predicting camptothecin response from cancer cell line gene expression

![Python](https://img.shields.io/badge/python-3.11-blue)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.3-orange)
![License](https://img.shields.io/badge/license-MIT-green)
![Cell lines](https://img.shields.io/badge/cell%20lines-943-lightgrey)
![Genes](https://img.shields.io/badge/genes-36%2C416-lightgrey)

Can baseline gene expression predict how sensitive a cancer cell line is to camptothecin, a topoisomerase I inhibitor? Across 943 cell lines the answer is yes. Establishing *why* the model works took longer than building it, and most of the first pass did not survive the audit.

This repository includes the analyses that failed as well as those that held.

**Contents**
[Key findings](#key-findings) ·
[Pipeline](#pipeline) ·
[Development and audit](#development-and-audit) ·
[Results](#results) ·
[Methodological choices](#methodological-choices) ·
[Limitations](#limitations) ·
[Related work](#related-work)

---

## Key findings

| | Result |
|---|---|
| Best model | Elastic Net on 5,000 genes, CV R² 0.470, test R² 0.534 |
| Cancer type alone | R² 0.241 |
| Strongest gene | SLFN11, negative in 17 of 18 tissues |
| Genes replicating on held-out data | 4 of 31 tested |
| Signature specific to TOP1? | No |
| Explained by proliferation rate? | No |

1. **SLFN11 accounts for most of the signal.** It survives tissue adjustment, held-out validation, and testing within individual cancer types. SLFN11 was an established marker before this work began, so recovering it is a positive control for the pipeline rather than a discovery.
2. **The model is not a tissue classifier.** Genes reach R² 0.470 against 0.241 for cancer type alone, and performance holds on cancer types absent from training.
3. **The non-SLFN11 signal remains unexplained.** Two candidate explanations were tested directly and both were rejected: specificity to topoisomerase I, and proliferation rate.

### Chain of reasoning

Each claim was tested against a mundane alternative explanation before being accepted. The diagram shows the sequence and the evidence that closed each question.

```mermaid
flowchart TD
    S["Gene expression predicts<br/>camptothecin response<br/>test R2 = 0.53"]
    Q1{"Is it just<br/>cancer type?"}
    Q2{"Is it specific<br/>to TOP1?"}
    Q3{"Is it just<br/>proliferation rate?"}
    R["Real signal, unexplained<br/>beyond SLFN11"]

    S --> Q1
    Q1 -->|"No. Genes 0.470 vs tissue 0.241<br/>and it works on unseen tissues"| Q2
    Q2 -->|"No. TOP1 minus microtubule excess<br/>is 0.018, CI contains zero"| Q3
    Q3 -->|"No. Proliferation alone gives R2 0.003<br/>and candidates survive adjusting for it"| R

    style S fill:#d1fae5,stroke:#047857,color:#064e3b
    style R fill:#f3e8ff,stroke:#7e22ce,color:#3b0764
```

![SLFN11 within each tissue](figures_v2/06_slfn11_within_tissue.png)

## Data

| Source | Content used |
|---|---|
| [GDSC2](https://www.cancerrxgene.org/downloads/bulk_download) | Camptothecin (DRUG_ID 1003) `LN_IC50`, plus nine further drugs for the specificity tests |
| [Cell Model Passports](https://cellmodelpassports.sanger.ac.uk/downloads) | Merged Sanger and Broad RNA-seq, RSEM log2(TPM + 1) |
| GDSC cell line annotation | Tissue of origin |

943 cell lines across 19 tissues, 546 from Broad and 397 from Sanger. The raw files exceed GitHub's size limits; [`data/README.md`](data/README.md) gives download instructions.

## Pipeline

```mermaid
flowchart TD
    A["GDSC2<br/>camptothecin LN_IC50"]
    B["Cell Model Passports<br/>RNA-seq, 36,416 genes"]
    C["Matched set<br/>943 cell lines, 19 tissues"]
    D{"80 / 20 split<br/>stratified by data source"}
    E["Training set<br/>754 lines"]
    F["Test set, 189 lines<br/>untouched until the end"]
    G["Filter on training data only:<br/>expressed protein-coding genes<br/>36,416 to 14,977"]
    H["Top 5,000 by variance"]
    I["Elastic Net<br/>nested 5-fold CV"]
    J["Stability selection<br/>25 refits, keep genes picked in 80 percent"]
    K["23 candidate genes"]
    L["Independent validation<br/>4 replicate"]
    M["Specificity tests<br/>other drugs, bootstrap, proliferation"]

    A --> C
    B --> C
    C --> D
    D --> E
    D --> F
    E --> G --> H --> I --> J --> K
    K --> L
    F --> L
    L --> M

    style F fill:#7f1d1d,stroke:#f87171,color:#fef2f2
    style L fill:#14532d,stroke:#4ade80,color:#f0fdf4
```

The test set is marked in red because it remained sealed until the validation step. Every filter, hyperparameter and gene selection was decided on training data alone.

### Gene attrition

```mermaid
flowchart LR
    A["36,416<br/>measured in both<br/>Broad and Sanger"]
    B["14,977<br/>expressed and<br/>protein-coding"]
    C["5,000<br/>most variable<br/>given to the model"]
    D["23<br/>stable across<br/>25 refits"]
    E["4<br/>replicated on<br/>the test set"]
    F["1<br/>SLFN11, already<br/>a known marker"]

    A --> B --> C --> D --> E --> F
    style E fill:#dcfce7,stroke:#15803d,color:#14532d
    style F fill:#fef3c7,stroke:#b45309,color:#78350f
```
The held-out validation tested 31 genes rather than 23: the 23 tissue-adjusted candidates together with the 12 of the original 16 that cleared the expression filter, 4 genes being common to both.

---

## Development and audit

### First pass

Cleaning retained the 36,416 genes measured by both Broad and Sanger. After matching to camptothecin response and an 80/20 split, Ridge, Lasso, Elastic Net and Random Forest all produced workable models, with Random Forest best at test R² 0.55.

Stability selection then refit Elastic Net 25 times across different slices of the training data, keeping genes chosen in at least 80% of runs. That produced 26 stable genes, 16 of them protein-coding. SLFN11 was selected 25 times out of 25, with a correlation of −0.51.

At that point the analysis had a model explaining half the variance and 16 candidate biomarkers, and stopping there would have been easy.

### Audit

Two problems stood out. Blood cancers are far more sensitive to camptothecin than solid tumours, and gene expression carries a strong tissue signature, so the model might have been recognising leukemia lines rather than drug biology. Several selected features were also pseudogenes, which usually indicates RNA-seq reads mapping to the wrong location.

The analysis was rebuilt on the same split:

- Expressed protein-coding genes filtered before any modelling, reducing 36,416 to 14,977, then the 5,000 most variable
- Tissue added as an explicit covariate, with tissue-only and SLFN11-only baselines for comparison
- Nested cross-validation in place of comparing four models on the test set
- Whole cancer types held out, forcing prediction on unseen tissues
- Candidate genes re-tested on the 189 untouched test cell lines

Four of the 16 candidates proved not to be expressed widely enough to test. Of 31 genes tested on held-out data, 4 replicated. From the original 16, only SLFN11 survived.

### Specificity control

With tissue accounted for, the strongest remaining evidence was that the camptothecin model also predicted four other TOP1 inhibitors at ρ near 0.73 while failing on trametinib. That resembled mechanism.

It was not. Camptothecin's IC50 correlates with irinotecan at 0.93, with cisplatin at 0.85, and with paclitaxel at 0.57 despite paclitaxel acting through an unrelated mechanism. Cytotoxic drug responses in GDSC2 share a common axis, so a model predicting camptothecin predicts correlated drugs automatically. Trametinib was also a weak control, since it barely correlates with camptothecin to begin with.

The test was rebuilt with cytotoxic but non-DNA-damaging controls and bootstrapped. The result was negative.

---

## Results

### What predicts response

Nested 5-fold CV on training data, then a single score on the held-out test set.

| Model | CV R² | Test R² |
|---|---|---|
| Tissue only | 0.241 ± 0.051 | 0.281 |
| SLFN11 only | 0.268 ± 0.042 | 0.213 |
| SLFN11 + tissue | 0.407 ± 0.054 | 0.423 |
| Elastic Net, 5,000 genes | 0.470 ± 0.041 | 0.534 |
| Elastic Net + tissue | 0.470 ± 0.041 | 0.534 |

Genes outperform tissue roughly two to one, ruling out a pure tissue classifier. They add only 0.063 CV R² over SLFN11 plus tissue, which is real but modest: most of the signal is one gene and the cancer type.

Adding tissue to the gene model changed nothing to three decimal places. The penalised model discards the one-hot tissue columns entirely, consistent with Huang et al. (2020), who report that conventional ways of supplying tissue of origin fail to improve prediction.

![Model comparison](figures_v2/02_model_comparison.png)

### Unseen cancer types

Holding out whole tissues forces prediction on cancer types absent from training.

Pooled R² was 0.462, marginally below the 0.470 from random splits. Median within-tissue Spearman was 0.57 for the gene model against 0.45 for SLFN11 alone, with the gene model ahead in 15 of 18 tissues. The gap was widest in large intestine (0.66 against −0.11) and digestive system (0.51 against 0.09).

![Within-tissue performance](figures_v2/03_unseen_tissue_within_spearman.png)

<a name="is-it-top1-specific"></a>
### Is the signature specific to TOP1? No

Applying the camptothecin model unchanged to other drugs appears convincing:

| Drug | Mechanism | Model ρ |
|---|---|---|
| Camptothecin | TOP1 | 0.766 |
| Topotecan | TOP1 | 0.733 |
| LMP744 | TOP1 | 0.733 |
| Irinotecan | TOP1 | 0.730 |
| SN-38 | TOP1 | 0.702 |
| Trametinib | MEK | −0.072 (p = 0.32) |

![Transfer across drugs](figures_v2/07_cross_drug_check.png)

Most of that is arithmetic. A model scoring 0.766 on camptothecin should score roughly 0.766 × 0.93 ≈ 0.71 on irinotecan purely because the two responses correlate.

The corrected test asks whether each drug exceeds what the drug-to-drug correlation alone predicts, with cytotoxic controls that do not damage DNA, bootstrapped over 2,000 resamples of the test cell lines.

| Drug | Mechanism | Excess over expected | 95% CI |
|---|---|---|---|
| Cisplatin | DNA crosslinker | +0.080 | [+0.010, +0.141] |
| LMP744 | TOP1 | +0.071 | [−0.008, +0.136] |
| Vinblastine | microtubule | +0.069 | [−0.045, +0.169] |
| Topotecan | TOP1 | +0.048 | [−0.018, +0.110] |
| SN-38 | TOP1 | +0.028 | [−0.024, +0.074] |
| Irinotecan | TOP1 | +0.022 | [−0.021, +0.059] |
| Docetaxel | microtubule | +0.001 | [−0.145, +0.128] |
| Paclitaxel | microtubule | +0.000 | [−0.111, +0.099] |
| Trametinib | MEK | −0.107 | [−0.256, +0.049] |

TOP1 drugs averaged +0.034 excess against +0.026 for microtubule drugs. The difference is +0.018 with a 95% CI of [−0.065, +0.118], which contains zero.

![Bootstrap intervals](figures_v2/10_specificity_bootstrap.png)

Two qualifications matter here.

This is absence of evidence rather than evidence of absence. The interval also contains +0.1, so a modest real effect cannot be excluded with 189 test cell lines. The test cannot resolve the question either way.

The single drug exceeding expectation is cisplatin, a crosslinker rather than a TOP1 inhibitor, while the three microtubule poisons sit at essentially zero. The pattern therefore separates DNA-damaging from non-DNA-damaging drugs rather than TOP1 from the rest. That is consistent with Zoppoli et al., who found SLFN11 correlating with alkylating agents and TOP2 inhibitors. On this evidence the signature is better described as a DNA-damage response signature.

### Proliferation rate does not explain it

Camptothecin kills during DNA replication, and the pathway analysis showed Myc targets, E2F targets and G2-M checkpoint all marking sensitivity. Growth rate was the obvious candidate explanation. It does not hold.

GDSC publishes no doubling times, so a proliferation score was built from the Hallmark E2F Targets and G2-M Checkpoint gene sets, 326 of 327 genes being present in the data.

| Model | CV R² |
|---|---|
| Proliferation only | 0.003 |
| Proliferation + tissue | 0.239 |
| SLFN11 + proliferation + tissue | 0.408 |

Proliferation alone explains essentially nothing despite correlating with response at ρ = −0.177 (p = 4 × 10⁻⁸). Adding it to tissue moves R² from 0.241 to 0.239; adding it to SLFN11 plus tissue moves 0.407 to 0.408.

The candidate genes are equally unaffected:

| Gene | Tissue adjusted | Tissue + proliferation adjusted |
|---|---|---|
| SLFN11 | −0.459 | −0.475 |
| CRYAB | +0.287 | +0.298 |
| PEA15 | +0.260 | +0.212 |
| SLC38A5 | −0.246 | −0.230 |

All four survive, and 80% of the model's association with response persists after removing tissue and proliferation together.

The GSEA result was misleading because cell-cycle genes are heavily co-expressed: a weak signal shared across hundreds of them produces a large NES while explaining almost no variance. This is the same inflation already flagged in the Reactome output, now quantified.

### SLFN11 within cancer types

SLFN11's correlation with LN_IC50 is negative in 17 of 18 tissues and remains significant after FDR correction in 12. Barretina et al. found it significant in 12 of 16 CCLE lineages, a close match.

### Replicated genes

| Gene | Train partial r | Test partial r | Test FDR | Origin |
|---|---|---|---|---|
| SLFN11 | −0.482 | −0.459 | <0.001 | original 16 |
| CRYAB | 0.199 | 0.287 | 0.001 | tissue-adjusted selection |
| PEA15 | 0.158 | 0.260 | 0.003 | tissue-adjusted selection |
| SLC38A5 | −0.174 | −0.246 | 0.005 | tissue-adjusted selection |

![Train vs test replication](figures_v2/05_train_vs_test_validation.png)

None of the three new genes is a DNA-damage response gene.

**CRYAB** is a small heat shock protein and an established anti-apoptotic factor. Stable expression confers resistance to chemotherapy-induced apoptosis, partly through binding pro-caspase-3, and knockdown re-sensitises cells to TRAIL. Its direction here (marking resistance) fits, though as a general apoptotic brake rather than anything specific to topoisomerase I. This is the most plausible genuine mechanism of the three.

**PEA15** is also anti-apoptotic, binding FADD so that it cannot assemble apoptotic signalling complexes, and additionally anti-proliferative through sequestering ERK in the cytoplasm. Both properties predict the same direction, so the two cannot be separated in this data.

**SLC38A5** is an amino acid transporter upregulated across cancers to support rapid proliferation; knockdown slows proliferation without killing cells. It marks sensitivity here, exactly as a proliferation marker should for a drug that kills replicating cells, so the proliferation adjustment was expected to remove it. It did not (−0.246 to −0.230). This remains unexplained.

### Pathways

Pre-ranked GSEA over all 14,977 screened genes, with positive NES indicating higher expression in sensitive cells. Hallmark gave the interpretable output, with 40 of 50 sets reaching FDR < 0.25.

| Higher in sensitive | NES | Higher in resistant | NES |
|---|---|---|---|
| Myc Targets V2 | 3.06 | Protein Secretion | −2.15 |
| Myc Targets V1 | 2.96 | UV Response Dn | −2.07 |
| Allograft Rejection | 2.38 | Myogenesis | −1.95 |
| Interferon Alpha Response | 2.18 | Epithelial Mesenchymal Transition | −1.88 |
| Interferon Gamma Response | 1.90 | Hypoxia | −1.84 |
| E2F Targets | 1.83 | Glycolysis | −1.70 |
| G2-M Checkpoint | 1.73 | Estrogen Response Early | −1.79 |
| DNA Repair | 1.36 | | |

The proliferation block (Myc, E2F, G2-M) is the one that explained almost nothing under direct testing.

The interferon block is more informative, since SLFN11 is itself an interferon-stimulated gene and the Schlafen family are classical interferon-inducible genes. The simplest reading is that the interferon signature reflects whatever drives SLFN11 expression rather than a separate mechanism.

On the resistant side, EMT and hypoxia are both well-described chemoresistance phenotypes, which serves as a sanity check.

![GSEA pathways](figures_v2/08_gsea_top_pathways.png)

One caution about the Reactome output in `results_v2/gsea_results.csv`: 414 of 1,086 sets clear FDR < 0.25, and the leading entries are largely the same ribosomal protein genes under different labels. "Influenza Infection" scores highly because that pathway contains ribosomal genes, not for any viral reason. The Reactome block should be read as one finding rather than hundreds.

---

## Methodological choices

Points where a different decision would have been defensible. These are the places worth challenging in review.

| Choice | Rationale | Trade-off |
|---|---|---|
| 5,000 most variable genes | Keeps Elastic Net tractable on a laptop | Cutoff is arbitrary; sensitivity to it is untested |
| Protein-coding filter applied before modelling | The first pass selected pseudogenes, likely read-mapping artefacts | Assumes non-coding RNA carries no signal here |
| Product rule as the specificity benchmark | Closed form, straightforward to bootstrap | First-order approximation assuming one shared factor between drugs |
| Tissue as one-hot covariate | Directly measures how much tissue accounts for | The penalty zeroes the columns; Huang et al. tune per tissue instead |
| Mean z-score for the proliferation score | GDSC publishes no doubling times | Cruder than ssGSEA, which weakens a null result |
| Split stratified by data source | Guards against a Broad/Sanger batch effect | Stratifying by tissue may have suited the final analysis better |
| Test set used once per analysis | Each use is independent | Across three notebooks, cumulative exposure is arguable |

---

## Limitations

- Three replicated genes is a thin yield, all with modest effect sizes (|r| ≈ 0.25 to 0.29). SLFN11 does the substantive work.
- No causal evidence. Zoppoli et al. established SLFN11 causally with siRNA silencing; a correlational analysis cannot.
- Cell lines only, with no patient data and no external cohort. Transfer was tested across drugs, not across datasets.
- The tissue adjustment is a linear mean shift and will not remove more complex tissue structure.
- Small tissue groups (thyroid n=16, myeloma n=17) give unstable per-tissue estimates.
- The specificity test is underpowered: 189 test cell lines cannot resolve a difference of 0.018.
- The non-SLFN11 signal is unidentified.

## Next steps

- [ ] Replicate under the GDSC1 assay (coded in notebook 03, requires the 52 MB download)
- [ ] External validation on CCLE or PRISM, where expression comes from a different source
- [ ] Test the DNA-damage reading against further crosslinkers and alkylating agents, since it currently rests on cisplatin alone
- [ ] Characterise the non-SLFN11 signal

Completed: tissue covariate and leave-one-cancer-type-out, nested CV, baselines, held-out gene validation, cross-drug transfer with controls, pre-ranked GSEA, bootstrap intervals, proliferation adjustment, literature review of the new candidates.

## Related work

SLFN11 was established before this work, so recovering it is a positive control. Fuller notes in [`docs/literature_review.md`](docs/literature_review.md).

| Paper | Finding | Relevance |
|---|---|---|
| Zoppoli et al., *PNAS* 2012 | SLFN11 was the standout gene across four TOP1 inhibitors in the NCI-60, confirmed causally by siRNA silencing | The same question on 60 cell lines rather than 943, with causal evidence this analysis cannot provide |
| Barretina et al., *Nature* 2012 | In CCLE, SLFN11 was the top correlate of irinotecan and topotecan sensitivity, holding in 12 of 16 lineages | Benchmark for the within-tissue result here: 12 of 18 |
| Murai et al., *Mol Cell* 2018 | Under camptothecin-induced replication stress, SLFN11 binds chromatin at stressed forks and halts fork progression | Mechanism, established with camptothecin itself |
| Iorio et al., *Cell* 2016 | Mapped alterations from 11,289 tumours onto 1,001 cell lines against 265 drugs | Source of the drug response data |
| Costello et al., *Nat Biotechnol* 2014 | Of 44 benchmarked algorithms, expression was the best single data type | Justification for expression-only input |
| Kurilov et al., *Sci Rep* 2020 | Tissue type is predictable with high accuracy; drug response is not | Early warning that tissue is the easy signal |
| Huang et al., *PLoS Comput Biol* 2020 | TG-LASSO tunes the penalty per tissue; conventional ways of adding tissue did not improve prediction | Explains why the tissue covariate had no effect here |
| Lloyd et al., *PLoS Comput Biol* 2021 | Pan-cancer models predict between-tissue response well (ρ 0.88-0.98) but only 5 of 10 cancer types show within-tissue signal | Basis for the within-tissue metrics |

## Repository

```
notebooks/
  01_camptothecin_response_modelling.ipynb   #first pass
  02_camptothecin_pipeline_v2.ipynb          #audit, specificity, proliferation
results/        #gene tables from notebook 01
results_v2/     #tables from notebook 02, including the full GSEA output
figures/        #plots from notebook 01
figures_v2/     #plots from notebook 02
docs/literature_review.md
data/README.md  #download instructions for the raw data
```

## Running it

```bash
git clone https://github.com/Mrunali-Mh03/camptothecin-response-biomarkers.git
cd camptothecin-response-biomarkers
pip install -r requirements.txt
```

Download the data as described in `data/README.md`, then run the notebooks in order. Notebook 01 requires about 16 GB of RAM for the full 36k-gene fits; notebook 02 is lighter, modelling 5,000 genes.

Python, pandas, NumPy, scikit-learn, SciPy, statsmodels, matplotlib, seaborn, MyGene.info, gseapy.

## Author

Mrunali Mhatre, MSc Bioinformatics.

## References

1. Zoppoli G, Regairaz M, Leo E, Reinhold WC, Varma S, Ballestrero A, Doroshow JH, Pommier Y. Putative DNA/RNA helicase Schlafen-11 (SLFN11) sensitizes cancer cells to DNA-damaging agents. *Proc Natl Acad Sci U S A.* 2012;109(37):15030–15035. doi:10.1073/pnas.1205943109
2. Barretina J, Caponigro G, Stransky N, et al. The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity. *Nature.* 2012;483(7391):603–607. doi:10.1038/nature11003
3. Murai J, Tang S-W, Leo E, et al. SLFN11 blocks stressed replication forks independently of ATR. *Mol Cell.* 2018;69(3):371–384.e6. doi:10.1016/j.molcel.2018.01.012
4. Iorio F, Knijnenburg TA, Vis DJ, et al. A landscape of pharmacogenomic interactions in cancer. *Cell.* 2016;166(3):740–754. doi:10.1016/j.cell.2016.06.017
5. van der Meer D, Barthorpe S, Yang W, et al. Cell Model Passports: a hub for clinical, genetic and functional datasets of preclinical cancer models. *Nucleic Acids Res.* 2019;47(D1):D923–D929. doi:10.1093/nar/gky872
6. Costello JC, Heiser LM, Georgii E, et al. A community effort to assess and improve drug sensitivity prediction algorithms. *Nat Biotechnol.* 2014;32(12):1202–1212. doi:10.1038/nbt.2877
7. Kurilov R, Haibe-Kains B, Brors B. Assessment of modelling strategies for drug response prediction in cell lines and xenografts. *Sci Rep.* 2020;10:2849. doi:10.1038/s41598-020-59656-2
8. Lloyd JP, Soellner MB, Merajver SD, Li JZ. Impact of between-tissue differences on pan-cancer predictions of drug sensitivity. *PLoS Comput Biol.* 2021;17(2):e1008720. doi:10.1371/journal.pcbi.1008720
9. Huang EW, Bhope A, Lim J, Sinha S, Emad A. Tissue-guided LASSO for prediction of clinical drug response using preclinical samples. *PLoS Comput Biol.* 2020;16(1):e1007607. doi:10.1371/journal.pcbi.1007607
10. Kamradt MC, Lu M, Werner ME, et al. The small heat shock protein alpha B-crystallin is a novel inhibitor of TRAIL-induced apoptosis that suppresses tumorigenesis. *J Biol Chem.* 2005;280(12):11059–11066.
11. Malone D, Lardelli RM, Li M, David M. Dephosphorylation activates the interferon-stimulated Schlafen family member 11 in the DNA damage response. *J Biol Chem.* 2019;294(40):14674–14685.
12. Bhutia YD, Ganapathy V. SLC6A14 and SLC38A5 drive the glutaminolysis and serine-glycine-one-carbon pathways in cancer. *Pharmaceuticals.* 2021;14(3):216. doi:10.3390/ph14030216

# Literature review

Published work behind this project, grouped by the role each paper plays. For each one: what it did, and why it matters here.

> **Status.** Both notebooks have been run in full; all results are in the README.

---

## 1. SLFN11 as a marker of sensitivity to DNA-damaging drugs

### Zoppoli et al. (2012) — the original discovery

> Zoppoli G, Regairaz M, Leo E, Reinhold WC, Varma S, Ballestrero A, Doroshow JH, Pommier Y.
> **Putative DNA/RNA helicase Schlafen-11 (SLFN11) sensitizes cancer cells to DNA-damaging agents.**
> *Proc Natl Acad Sci U S A.* 2012;109(37):15030–15035. doi:10.1073/pnas.1205943109

- Correlated the activity of four topoisomerase I (TOP1) inhibitors with transcriptome data across the NCI-60 cell line panel.
- A single gene, SLFN11, stood out. Its expression correlated with response not only to TOP1 inhibitors but also to TOP2 inhibitors, alkylating agents and DNA synthesis inhibitors.
- In their screen, 294 genes correlated with camptothecin response, 217 with topotecan and 699 with irinotecan — SLFN11 was the gene shared across drug classes.
- They went beyond correlation: silencing SLFN11 with siRNA changed cell death and cell-cycle arrest after DNA-damaging drugs, in cells from different tissues of origin.
- High SLFN11 also independently predicted overall survival in ovarian cancer patients given cisplatin-containing regimens.

**Relevance to this project.** This is the closest published analogue of notebook 01. Same question, same drug class, 60 cell lines instead of 943. Their siRNA experiments supply the causal evidence that a correlational ML analysis cannot. Their result across tissues of origin is also the first hint that SLFN11 is not merely a tissue marker.

### Barretina et al. (2012) — independent discovery in the CCLE

> Barretina J, Caponigro G, Stransky N, Venkatesan K, Margolin AA, Kim S, et al.
> **The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity.**
> *Nature.* 2012;483(7391):603–607. doi:10.1038/nature11003

- Assembled expression, copy number and sequencing data for 947 human cancer cell lines, with drug profiling across 24 compounds.
- SLFN11 expression was the top correlate of sensitivity to irinotecan and topotecan, and it held up in 12 of 16 lineages (Pearson r ≥ 0.2).

**Relevance to this project.** Two groups found the same gene in the same year using different panels and different drugs, which is why SLFN11 is treated here as established rather than novel. The "12 of 16 lineages" result is the published version of the within-tissue check in notebook 02, section 8. This analysis found SLFN11 significant in 12 of 18 tissues, closely matching their 12 of 16 lineages.

### Murai et al. (2018) — the mechanism

> Murai J, Tang S-W, Leo E, Baechler SA, Redon CE, Zhang H, et al.
> **SLFN11 blocks stressed replication forks independently of ATR.**
> *Mol Cell.* 2018;69(3):371–384.e6. doi:10.1016/j.molcel.2018.01.012

- Under replication stress caused by camptothecin, SLFN11 binds chromatin at stressed replication foci through RPA1, together with the replication helicase subunit MCM3.
- Unlike ATR, it does not block the start of replication; it halts fork progression and opens chromatin across replication initiation sites.
- The block is effectively permanent, which is why SLFN11-positive cells die far more readily under DNA-targeting drugs than SLFN11-negative cells.

**Relevance to this project.** Supplies the biological mechanism behind the statistical association, and does so using camptothecin itself. This is what turns "SLFN11 correlates with IC50" into an explanation.

---

## 2. The data resources

### Iorio et al. (2016) — GDSC

> Iorio F, Knijnenburg TA, Vis DJ, Bignell GR, Menden MP, Schubert M, et al.
> **A landscape of pharmacogenomic interactions in cancer.**
> *Cell.* 2016;166(3):740–754. doi:10.1016/j.cell.2016.06.017

- Mapped cancer-driven alterations found in 11,289 tumours across 29 tissues onto 1,001 molecularly annotated cancer cell lines, and correlated them with sensitivity to 265 drugs.

**Relevance to this project.** The reference for the GDSC drug-response data (`LN_IC50` for camptothecin, DRUG_ID 1003).

### van der Meer et al. (2019) — Cell Model Passports

> van der Meer D, Barthorpe S, Yang W, Lightfoot H, Hall C, Gilbert J, Francies HE, Garnett MJ.
> **Cell Model Passports — a hub for clinical, genetic and functional datasets of preclinical cancer models.**
> *Nucleic Acids Res.* 2019;47(D1):D923–D929. doi:10.1093/nar/gky872

- A curated database of cancer cell models with patient and clinical annotation plus processed genomic and functional datasets.
- RNA-seq read counts and TPM values for the Sanger and Broad sources are produced with RSEM, and TPM is reported after log2 transformation with a pseudo-count of 1, i.e. log2(TPM + 1).

**Relevance to this project.** The source of the expression matrix, and the reason the values in this analysis are already log-transformed — which is why no further log step is applied before scaling.

---

## 3. Methods: predicting drug response from expression

### Costello et al. (2014) — the NCI-DREAM benchmark

> Costello JC, Heiser LM, Georgii E, Gönen M, Menden MP, Wang NJ, et al. (NCI DREAM Community).
> **A community effort to assess and improve drug sensitivity prediction algorithms.**
> *Nat Biotechnol.* 2014;32(12):1202–1212. doi:10.1038/nbt.2877

- Assessed 44 drug sensitivity prediction algorithms in a blinded community challenge.
- Gene expression gave the best predictive power of the individual profiling data types, though combining independent data types improved performance further.
- The top-performing approaches modelled nonlinear relationships and incorporated biological pathway information.

**Relevance to this project.** Justifies using expression alone as the input. The nonlinear finding is why a Random Forest was included alongside the linear models, and the pathway finding motivates the GSEA step set up in notebook 02.

### Kurilov, Haibe-Kains & Brors (2020) — modelling strategies

> Kurilov R, Haibe-Kains B, Brors B.
> **Assessment of modelling strategies for drug response prediction in cell lines and xenografts.**
> *Sci Rep.* 2020;10:2849. doi:10.1038/s41598-020-59656-2

- Compared modelling strategies across CCLE, CTRP, GDSC and gCSI. The drug response metric, the molecular data type and the number of training samples all substantially affected accuracy.
- Regularised regression (lasso, elastic net, ridge) is among the standard approaches in this field.
- Directly compared drug response prediction with tissue type prediction: unlike drug response, tissue type can be predicted with high accuracy.

**Relevance to this project.** Confirms the model choices are conventional, and gives the first warning that tissue identity is the easy signal in this kind of data.

---

## 4. The confounding problem this project corrects

### Lloyd et al. (2021) — tissue confounding measured directly

> Lloyd JP, Soellner MB, Merajver SD, Li JZ.
> **Impact of between-tissue differences on pan-cancer predictions of drug sensitivity.**
> *PLoS Comput Biol.* 2021;17(2):e1008720. doi:10.1371/journal.pcbi.1008720

- Built pan-cancer MEK-inhibitor response models on two datasets (346 and 504 cell lines) using expression, mutation and copy number data.
- Between-tissue drug responses were predicted very accurately (ρ = 0.88–0.98), but only 5 of 10 cancer types showed successful within-tissue prediction (ρ = 0.11–0.64).
- Drug response and molecular features both vary by tissue, so response can be predicted from tissue type alone, and tissue-specific molecular properties can drive a pan-cancer model's apparent performance without any within-cancer-type signal.
- Recommends treating tissue of origin as a key consideration, and applying cancer-type-specific thinking before any clinical translation.

**Relevance to this project.** This is the direct justification for notebook 02. In GDSC2, cancer type alone explains roughly 28% of the variance in camptothecin response, so a pan-cancer R² can be inflated the same way. The within-tissue Spearman metric that notebook 02 computes (sections 4 and 8) follows the evaluation this paper recommends.

### Huang et al. (2020) — TG-LASSO, and a caveat

> Huang EW, Bhope A, Lim J, Sinha S, Emad A.
> **Tissue-guided LASSO for prediction of clinical drug response using preclinical samples.**
> *PLoS Comput Biol.* 2020;16(1):e1007607. doi:10.1371/journal.pcbi.1007607

- Evaluated how well algorithms trained on cell line expression and drug response predict the clinical drug response of real patients. Regularised regression methods gave the better prediction performance.
- Their TG-LASSO method handles tissue differently: rather than adding tissue as a feature, it trains on all cell lines but tunes the LASSO penalty separately per tissue, so each tissue gets its own number of predictive genes. It improved predictions for 7 of 13 drugs.
- **Important caveat for this project:** they report that *common methods of including information on the tissue of origin did not improve the results.* A one-hot tissue covariate is one of those common methods.

Related: **TINDL** (Hostallero DE, Wei L, Wang L, Cairns J, Emad A. *Genomics Proteomics Bioinformatics.* 2023. doi:10.1016/j.gpb.2023.01.006) applies a tissue-informed normalisation to account for tissue and cancer type in a deep-learning model.

**Relevance to this project.** Two things. First, it confirms that handling tissue explicitly is an accepted part of this field rather than an ad-hoc fix. Second, and more usefully, it warns that the simplest version of that fix may not help: the one-hot tissue covariate in notebook 02 section 3 is there to *measure* how much of the signal tissue accounts for, not to boost accuracy. Adding tissue to the gene model here changed R² not at all, which matches Huang et al. exactly: the penalised model discards the one-hot tissue columns.

---

### SLFN11 as an interferon-stimulated gene

> Malone D, Lardelli RM, Li M, David M.
> **Dephosphorylation activates the interferon-stimulated Schlafen family member 11 in the DNA damage response.**
> *J Biol Chem.* 2019. PMID: 31395656
>
> Mavrommatis E, Fish EN, Platanias LC.
> **The Schlafen family of proteins and their regulation by interferons.**
> *J Interferon Cytokine Res.* 2013;33(4):206–210. doi:10.1089/jir.2012.0133

- SLFN11 is an interferon-stimulated gene; several Schlafen genes are induced as classical interferon-stimulated genes.
- Murai Y et al. (*iScience* 2021;24(10):103173, doi:10.1016/j.isci.2021.103173) report that SLFN11 expression is high in leukemia and confers response to DNA-targeted agents, and that it is regulated through JAK, AKT, ERK and ETS signalling.

**Relevance to this project.** The GSEA found interferon alpha and gamma response among the strongest sensitivity-associated Hallmark sets, separate from the proliferation signal. This literature explains it: the interferon programme is upstream of SLFN11 itself, so the pathway result is plausibly a reflection of SLFN11's own regulation rather than an independent mechanism. The leukemia observation also matches: leukemia is among the more camptothecin-sensitive tissues in this analysis.

## 5. How this project sits in the literature

| Published finding | What this project does with it |
|---|---|
| SLFN11 predicts TOP1-inhibitor sensitivity (Zoppoli 2012; Barretina 2012) | Treated as a **positive control**: an unsupervised pipeline over 36,416 genes should recover it, and does |
| SLFN11 holds in 12 of 16 lineages (Barretina 2012) | Re-tested per tissue on 943 GDSC2 cell lines: negative in 17/18, significant in 12/18 |
| SLFN11 blocks stressed forks under camptothecin (Murai 2018) | Supplies the mechanism; motivated the cross-drug check. That check found the wider signature is **not** TOP1-specific — only SLFN11 itself behaves like TOP1 biology |
| Tissue drives pan-cancer performance (PMC7906305; Kurilov 2020) | Addressed in notebook 02 by tissue-adjusted screening, leave-tissue-out validation and within-tissue metrics |
| Pathway information improves prediction (Costello 2014) | Pre-ranked GSEA over all screened genes: proliferation (Myc, E2F, G2-M) and interferon response mark sensitivity |

**One finding worth connecting to Zoppoli 2012.** In the mechanism-specificity test, cisplatin — a DNA crosslinker, not a TOP1 inhibitor — showed the largest excess over what drug–drug correlation predicts. Zoppoli et al. reported that SLFN11 correlates with response to TOP2 inhibitors, alkylating agents and DNA synthesis inhibitors as well as TOP1 inhibitors, so a DNA-damage-response signature rather than a TOP1 signature fits the published picture. With the error bars in this analysis, that is a hypothesis rather than a result.

**What is genuinely new here:** nothing about the biology. The contribution is methodological and educational — a reproducible pipeline on a larger panel (943 lines vs 60 in NCI-60), with an explicit audit of its own confounding, held-out validation of candidate genes, and a negative-control drug.

---

## Reading order if you are new to the topic

1. **Murai 2018** — understand what SLFN11 does to a cell
2. **Zoppoli 2012** — how it was found, and the experimental proof
3. **Barretina 2012** — independent confirmation at scale
4. **PMC7906305 (2021)** — why tissue confounding matters, and how to test for it
5. **Costello 2014** — the broader methods landscape

## 6. The three new candidate genes

Notebook 02 found CRYAB, PEA15 and SLC38A5 replicating on held-out data. None is a DNA-damage response gene.

### CRYAB (alpha-B crystallin / HspB5)

> Kamradt MC et al. **The small heat shock protein alpha B-crystallin is a novel inhibitor of TRAIL-induced apoptosis that suppresses tumorigenesis.** *J Biol Chem.* 2005. PMID: 15653686
>
> Malin D, Petrovic V, Strekalova E, Sharma B, Cryns VL. **alphaB-crystallin: Portrait of a malignant chaperone as a cancer therapeutic target.** *Pharmacol Ther.* 2016. PMID: 26820756

- Expression correlates with TRAIL resistance across a panel of human cancer cell lines; stable expression protects from TRAIL-induced caspase-3 activation, and RNA interference re-sensitises the cells.
- Confers resistance to chemotherapy-induced apoptosis, in part by binding pro-caspase-3; it also binds XIAP to inhibit caspase activity.
- Linked to a more metastatic phenotype in cisplatin-resistant ovarian cancer cells.

**Relevance.** Direction matches this analysis (CRYAB marks resistance), and it is the most plausible genuine mechanism among the three. But it is a general apoptotic brake, nothing specific to TOP1.

### PEA15 (PED)

> Sulzmaier FJ, Opoku-Ansah J, Ramos JW. **Phosphorylation is the switch that turns PEA-15 from tumor suppressor to tumor promoter.** *Small GTPases.* 2012. PMID: 22694972
>
> Fiory F et al. *(PED/PEA-15 reviews)*, and Atlas of Genetics and Cytogenetics in Oncology and Haematology, PEA15 entry.

- An anti-apoptotic protein over-expressed in several human cancers, carrying a death effector domain; it binds FADD so that FADD cannot assemble apoptotic signalling complexes.
- Increased levels are reported to affect sensitivity to anti-cancer agents.
- **Also anti-proliferative:** PEA-15 sequesters ERK in the cytoplasm, blocking ERK-dependent transcription and cell proliferation.

**Relevance.** Both properties predict the same direction observed here, so this analysis cannot distinguish an apoptotic mechanism from a proliferative one. Given the proliferation confound in section 9b, the proliferative explanation is at least as likely.

### SLC38A5 (SNAT5)

> Bhutia YD, Ganapathy V et al. **SLC6A14 and SLC38A5 drive the glutaminolysis and serine-glycine-one-carbon pathways in cancer.** *Pharmaceuticals.* 2021;14(3):216. doi:10.3390/ph14030216
>
> **Amino acid transporter SLC38A5 is a tumor promoter and a novel therapeutic target for pancreatic cancer.** *Sci Rep.* 2023;13:16863. doi:10.1038/s41598-023-43983-1

- A sodium-coupled neutral amino acid transporter, upregulated across cancers to import glutamine, serine, glycine and methionine, with functional features suited to rapid proliferation.
- Knockdown in triple-negative breast cancer cells significantly reduces proliferation **without inducing cell death**.
- Upregulation promotes proliferation, migration and invasion in osteosarcoma.

**Relevance.** This analysis found higher SLC38A5 marking sensitivity, which is exactly what a proliferation marker should do for a drug that kills replicating cells. The honest reading is a proxy for proliferative state, not a drug-response gene.

### What this adds

The literature independently supports the section 9b conclusion. Of three replicated candidates, one is a general apoptotic brake, one is ambiguous between apoptosis and proliferation, and one is a proliferation-linked transporter. None connects to DNA-damage response, and only SLFN11 does.

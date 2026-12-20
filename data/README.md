# Data

The raw data is not stored in this repository because the files are too large (the RNA-seq TPM file alone is about 340 MB). Download it from the original sources.

## 1. Drug response: GDSC2

- Page: https://www.cancerrxgene.org/downloads/bulk_download
- Download **GDSC2-dataset** (fitted dose response). Save it as `GDSC2-dataset.csv`
- Optional: **Cell-line-annotation** (`Cell_Lines_Details.xlsx`) and **Compounds-annotation** (`Compounds-annotation.csv`)
- Camptothecin is `DRUG_ID = 1003`. The response used is `LN_IC50`.

## 2. Gene expression: Cell Model Passports

- Page: https://cellmodelpassports.sanger.ac.uk/downloads
- Download the merged RNA-seq dataset. The file used here is `rnaseq_merged_rsem_tpm_20260323.csv`.
- Values are RSEM log2(TPM + 1). Rows are genes and columns are cell lines (Sanger model IDs, `SIDM...`).
- Put it in a folder named `RNA_seq/` next to the notebook.

## Expected layout

```
notebooks/
├── 01_camptothecin_response_modelling.ipynb
├── GDSC2-dataset.csv
└── RNA_seq/
    └── rnaseq_merged_rsem_tpm_20260323.csv
```

Check the data licence terms on each site before you share or reuse the files.

# Human gut microbiota responses to Chinese medicinal materials are shaped by donor and excipient

Plotting scripts and input data for the main figures of the article.

## Contents

| Folder | Script | Panels | Input data |
|---|---|---|---|
| `Figure1` | `Figure1.R` | B-H | `data/Fig1B.csv` to `data/Fig1H.csv` |
| `Figure2` | `Figure2.R` | A-G | `data/Fig2A.csv` to `data/Fig2G.csv` |

Each panel has one input table. Figure 1A (study design) is a drawing prepared in Adobe Illustrator and has no script.

## Usage

Run each script from its own folder:

```
cd Figure1
Rscript Figure1.R
```

Each script reads the tables in `data/` and writes all panels to one PDF file. The final layout and labels of the published figures were adjusted in Adobe Illustrator.

## Software

R 4.5.3 with ggplot2 4.0.3, patchwork 1.3.2, and gggenes 0.7.0.

## Input tables

| File | Content |
|---|---|
| `Fig1B.csv` | log2 fold change (MDX vs water) and q value of the ten genera shown |
| `Fig1C.csv` | Mean NMF signature weights of the control samples by donor |
| `Fig1D.csv` | Number of CMMs in each cross-donor response class, by genus |
| `Fig1E.csv` | PERMANOVA results for pathway and species profiles |
| `Fig1F.csv` | log2 fold change (vs MDX) by treatment and genus; `Concordant` marks the dotted cells |
| `Fig1G.csv` | Number of treatments with a concordant increase or decrease, by genus |
| `Fig1H.csv` | LAB score by CMM and donor |
| `Fig2A.csv` | Relative abundance (%) of *P. acidilactici* and *P. pentosaceus* in the 866 samples |
| `Fig2B.csv` | Mean abundance (%) and log2 fold change of *P. acidilactici* for four CMMs; `NA`, not tested |
| `Fig2C.csv` | *P. acidilactici* (%) along the COF granule series in D1-D3; dose 0 is MDX |
| `Fig2D.csv` | *P. acidilactici* (%) in D1 for COF granules (dose 0 is MDX) and COF water extract (dose 0 is water) |
| `Fig2E.csv` | ddPCR copies per ng DNA with 95% confidence intervals |
| `Fig2F.csv` | Gene coordinates of the *pdu* locus of *P. acidilactici* J1 |
| `Fig2G.csv` | Stratified abundance (CPM) of pathway PWY-7013 by species |

CMM abbreviations and sample labels follow Supplementary Tables S1 and S2 of the article.

## Data availability

The raw metagenomic sequencing data are available in the Genome Sequence Archive under BioProject accession PRJCA081733 (https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA081733).

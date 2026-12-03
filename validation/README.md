# Validation scripts and settings

This directory records the external checks summarised in Supplementary Table S2. It is not part of the graphical application.

## Input

The input is `examples/genotype_matrix-2.xlsx` (88 samples × 10 SNPs, 44 P1 and 44 P7). The six LD-pruned representatives used for AMOVA are SNP_62, SNP_231, SNP_400, SNP_414, SNP_417 and SNP_720.

## Export from the application

Use **Load Existing Data** to open the matrix, then **Export SNP Formats**. Export GENEPOP, Arlequin, hierfstat, GenAlEx, FSTAT, POPGENE32 and STRUCTURE files with the same population assignment. VCF is export-only.

## R checks

```r
library(adegenet)
library(poppr)
library(hierfstat)
library(HardyWeinberg)

genepop <- read.genepop("tilapia.gen", ncode = 2)
genalex <- read.genalex("tilapia_genalex.csv")
structure <- read.structure("tilapia_structure.txt", n.ind = 88, n.loc = 10,
                            onerowperind = FALSE, col.lab = 1,
                            col.pop = 2, row.marknames = 0)

hier <- read.table("tilapia_hierfstat.txt", header = TRUE, na.strings = "00")
wc_result <- wc(hier, diploid = TRUE)
```

Expected dimensions after import: 88 individuals, 10 loci, 44 P1 and 44 P7, with two missing genotypes.

## HWE check

```r
library(HardyWeinberg)
# For each population × locus, pass the three genotype counts in the
# order hom1, heterozygote, hom2 used in Supplementary Table S2.
HWExact(c(39, 4, 0), pvaluetype = "selome")
```

The complete 20-row comparison is in `Supplementary_Table_S2.xlsx`, sheet `HWE`.

## Arlequin 3.5

Open the `.arp` export, select AMOVA, use the pairwise-difference distance and the two-population hierarchy. The archived run used 1,023 permutations; the seed was not recorded in the project log. The software-side AMOVA used 999 permutations with seed 42. Report SS_total = 198.375, SS_among = 5.080 and F_ST/Φ_ST as in the S2 sheet.

## Scope

These scripts document the reader commands and settings used for the cross-checks. They do not regenerate the chromatogram calls; those require the original `.ab1` files and MUSCLE 3.8.31.

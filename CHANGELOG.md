# Changelog

All notable changes to ABI-SNP Analyzer will be documented in this file.

## [1.1.4] - 2026-12-30

### Fixed
- **LD D′ normalisation (Reviewer 1, Revision 2, Q2).** `_ld_from_haplotypes()` in
  `linkage_analysis.py` had the two Lewontin D′ denominator branches interchanged
  and a spurious sign on the negative branch, producing |D′| > 1 (e.g. 1.5 on the
  reviewer's 10-individual phase-unambiguous example; up to ~20.5 in the
  distributed example workbook) or a clipped 1.0 in v1.1.3. Both branches now use
  the correct positive denominators (D >= 0: Dmax = min(p_A0*p_B1, p_A1*p_B0);
  D < 0: |Dmin| = min(p_A0*p_B0, p_A1*p_B1)), so D′ follows the sign of D and
  |D′| <= 1 by construction. The v1.1.3 corrected double-heterozygote EM posterior
  is retained. The example workbook's 90 within-population pairwise estimates are
  now all <= 1, and the reviewer's 10-individual example returns D′ = 0.375.
  Pairwise dosage r², permutation p-values, LD-block clustering and
  representative-SNP selection are unchanged.
- **Rejected QC states leaking into the genotype matrix (Reviewer 1, Revision 2,
  Q1).** `generate_iupac_sequence()` in `chromatogram.py` (the production path that
  feeds alignment and the final genotype matrix) previously masked only `trim_bp`
  edges and `ambiguous_3plus_peaks`, leaving `low_quality`, `no_signal` and
  `false_peak` positions as callable instrument bases that could be decoded as
  homozygotes and pass downstream filters — contradicting `basecall()`, which
  already emitted `N` for those states. The two paths now share one authoritative
  classifier (`REJECTED_QC_STATUSES`, `rejected_positions()`): every rejected
  state is masked to `N` in the IUPAC consensus and therefore absent (missing) in
  the genotype matrix. The main script passes the same `sigratio` and
  `minimum_base_quality` to both paths and counts rejected positions by state in
  the analysis metadata (`rejected_position_count`, `rejected_positions_by_status`).

### Added
- `tests/test_reviewer_r2_fixes_v114.py`: focused checks for D′ reference values
  (10-individual example 0.375, perfect coupling/repulsion +/-1, example workbook
  all <= 1) and for the QC rejected-state policy followed through
  `generate_iupac_sequence()` -> alignment -> `create_genotype_matrix()` ->
  `build_population_analysis_inputs()` (reviewer's four-sample AA/AG/GG +
  rejected-A case: called samples 4 -> 3).

### Verified
- Full test suite: 191 passing tests (182 prior + 9 new focused checks).
- End-to-end comparison on the tilapia traces that pass the ABIF structural QC
  (87 of the 88 distributed traces; `36_15.41892_P1D2.ab1` is rejected in both
  versions because its PLOC.2 positions are not strictly increasing), at the
  production thresholds (similarity 0.9, MAF 0.10, min observed heterozygosity
  0.10, min call rate 0.5): v1.1.4 produces the same 10 SNP columns and identical
  genotypes across all 870 cells (868 called, 2 missing) relative to v1.1.3, so
  the archived 880-cell matrix calls and population-genetic summaries are
  unaffected.

### Changed
- Version metadata, documentation, test harness and distribution files updated to
  v1.1.4. Historical `[1.1.3]` and earlier changelog entries and inline provenance
  comments are preserved.

## [1.1.3] - 2026-12-02

### Fixed
- Strict genotype import: half-missing calls no longer become homozygous, illegal multi-allelic strings are rejected instead of truncated, numeric allele codes are not mapped without an explicit scheme, and malformed VCF identifiers are rejected.
- Output isolation: a run only combines FASTA files produced by that run; duplicate input basenames are rejected; metadata contain only current-run outputs and no internal paths.
- Similarity filtering now excludes rejected sequences from consensus construction, coordinate mapping and BLAST input.
- LD D′ EM update corrected to the standard double-heterozygote configuration weight; D′ is constrained to [-1, 1] and covered by reference-value tests. The dosage r² pruning path is unchanged.
- WC84 groups with n = 1 use one consistent sample set across sums of squares, allele counts and variance components. AMOVA retains signed among-population components.
- Heterozygote validation uses the union of loci across all samples; truth-missing calls are not counted as precision false positives.
- ABIF parsing rejects missing/invalid FWO_ and malformed PLOC instead of silently guessing; missing PCON is explicit; zero-intensity channels are not valid peaks; consensus tie-breaking is deterministic.
- MUSCLE/BLAST path fields are honoured, PATH lookup is supported, temporary alignment files are always removed, and the GUI default-value hints are corrected.
- Stop now terminates an active MUSCLE/BLAST child process instead of only setting a flag.
- Frozen-build metadata now records installed package versions; third-party licence texts are included with source and release packages.

### Added
- Regression tests for malformed genotypes, stale-output isolation, excluded sequences, D′ reference values, WC84 singleton populations, ABIF quality failure, VCF identifiers and frozen-package metadata.
- `requirements-build-lock.txt` and `licenses/` for reproducible builds and redistribution notices.

### Changed
- Version and executable metadata updated to v1.1.3. Public documentation and manuscript-compatible statistics are synchronised.

## [1.1.2] - 2026-11-16

### Fixed
- **WC84 F-statistics.** Variance components (a, b, w) and the resulting
  F_ST / F_IS / F_IT were truncated at zero, discarding legitimate negative
  estimates (e.g. F_IS < 0 under heterozygote excess). Truncation is removed;
  the software now reproduces the reference Weir-Cockerham implementation
  `hierfstat::wc` locus-by-locus for both F_ST and F_IS (max |diff| < 1e-15
  over all ten SNPs).
- Reference AMOVA comparison value updated to the reproducible Arlequin 3.5
  run on the same six LD-pruned SNPs (F_ST = 0.0402, p = 0.00782).

### Verified
- AMOVA vs Arlequin 3.5, WC84 vs hierfstat 0.5.11 `wc()`, HWE vs
  HardyWeinberg 1.4 `HWExact`; see Supplementary Table S2.

## [1.1.1] - 2026-11-16

### Fixed
- **AMOVA variance-component scaling.** Pairwise-difference (Hamming)
  distances were squared a second time when forming the AMOVA sums of
  squares, inflating the among-population variance component and biasing
  Phi_ST upwards (e.g. 0.0463 instead of 0.0390 on the tilapia dataset).
  As pairwise difference is already the squared Euclidean distance for
  biallelic loci, the distances are now used directly (Σd/2N), matching
  Arlequin 3.5 term-by-term (SS_total = 198.375, SS_among = 5.080).
- Version identifier updated throughout (source file name, executable name,
  Windows version resource, spec, CITATION.cff and documentation).

### Verified
- Cross-validation against Arlequin 3.5 (AMOVA), hierfstat 0.5.11 (WC84
  F-statistics, reported as a distinct estimator) and two independent
  exact-HWE implementations; see Supplementary Table S2.

## [1.1.0] - 2026-10-11

### Added
- **VCF 4.2 export** (reviewer request / Major comment on data export).
  "Export SNP Formats" now also writes `.vcf`: one sample column per
  individual, unphased `0/0` / `0/1` / `1/1` genotypes (`./.` = missing) and
  `NS` plus one `AF` value per ALT allele in INFO.  CHROM/POS/REF/ALT come
  from the unique BLASTN mapping (minus-strand loci are complemented onto the
  reference-forward strand); reference-forward SNP names such as
  `NC_031982.2:26437556C>T` are parsed directly, and loci without a unique
  mapping fall back to the virtual `amplicon` contig with POS = consensus
  coordinate (declared in the VCF header).  VCF is export-only and is not
  auto-detected by "Load Existing Data".
- **Version 1.1.0.**  Executable name, Windows version resource,
  `CITATION.cff` and documentation updated from 1.0.0.
- **Genotype-call validation tool** (`heterozygote_validation.py`, Major 3b).
  Compares the software output against a manually curated truth table and
  reports heterozygote sensitivity/precision/F1 with Wilson 95% intervals, the
  full confusion matrix, and every discordant call classified as missed
  heterozygote / false heterozygote / allele mismatch / no-call. Accepts any
  exported genotype format as the software side and wide- or long-format truth
  tables (.xlsx/.csv, plain alleles or IUPAC codes).
- **Linked-SNP dual-mode analysis** (Major 4v). SNPs from the same amplicon
  are usually in strong LD; treating them as independent loci biases
  multi-locus estimates. `linkage_analysis.py` adds:
  - pairwise r² (unphased dosage estimator, Hill & Weir 1994 / PLINK `--r2`),
    D' (EM haplotype frequencies, Excoffier & Slatkin 1995) and a permutation
    p-value for every SNP pair, **estimated within each population** (pooling
    diverged populations inflates LD through the Wahlburg effect);
  - single-linkage clustering of SNPs into linkage blocks at a user-set r²
    threshold (default 0.80) with one representative SNP per block (lowest
    missing rate, then highest MAF);
  - a new analysis-mode dialog: *All SNPs*, *One representative SNP per
    linkage block* (default) or *Run both modes and compare*;
  - `linkage_report.xlsx` (Pairwise_LD / LD_Summary / Linkage_Blocks /
    Method) and a "Linkage / Modes" tab in the results window with the
    side-by-side mode comparison.
- **hierfstat export** (`.txt`): header row `pop <loci...>`, one row per
  individual, `A=1, T=2, C=3, G=4`, `00` = missing. Read in R with
  `read.table(file, header = TRUE)` and consumed by `hierfstat::basic.stats()`.
- **GenAlEx export** (`.csv`): GenAlEx 6.5 diploid codominant layout
  (3 header rows, 2 allele columns per locus, `0` = missing); opens directly
  in Excel and is read by `poppr::read.genalex()`.
- **Generic genotype import** — "Load Existing Data" now accepts every format
  written by "Export SNP Formats" (GENEPOP, Arlequin `.arp`, hierfstat,
  GenAlEx, FSTAT, POPGENE32, STRUCTURE) in addition to `genotype_matrix.xlsx`.
  The format is auto-detected, with a manual selection dialog as fallback,
  and population structure is restored so imported data feeds the
  population-genetics module directly.
- `snp_format_io.py`: standalone, GUI-agnostic import/export module with
  round-trip tests (`tests/test_snp_format_io.py`,
  `tests/test_gui_import_roundtrip.py`).

### Changed
- All export writers now share one implementation (`snp_format_io`), so an
  exported file is guaranteed to be re-importable.
- GENEPOP: locus names are no longer stripped of variant annotations
  (`SNP01_A>C` stays intact); population names and the allele coding are
  carried in the title line for loss-less re-import.
- Arlequin: locus names are carried in the `Title` tag (.arp has no locus
  field) and are restored on import.
- Files carrying >= 2 populations enable "Statistical Analysis" immediately
  after import, without visiting the Population Manager first.

### Fixed
- FSTAT missing genotypes were written as a single `0`, an invalid two-allele
  code; they are now written as `00`.
- GenAlEx/CSV headers containing commas are now parsed with a real CSV reader
  (a quoted title cell previously corrupted allele-code recovery).

## [1.0.0] — 2026-07-21

### Added
- End-to-end GUI workflow: ABIF parsing → MSA → genotyping → population genetics
- Multi-sample batch processing of `.ab1` Sanger sequencing files
- Base-quality filtering for heterozygote calling (min base quality = Q10)
- Trace plot (PNG) generation for quality control
- IUPAC consensus sequence assembly
- MUSCLE v5 multiple-sequence alignment integration
- BLASTN reference-genome mapping (optional)
- Diploid genotype matrix generation with chromosome coordinates
- Population genetic statistics: Ho, He, PIC, Hardy-Weinberg exact test,
  F-statistics (WC84), AMOVA (Excoffier 1992)
- Export formats: Arlequin (.arp), GENEPOP, FSTAT, STRUCTURE, POPGENE32 (.pop)
- MIT License

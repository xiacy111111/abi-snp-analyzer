# Validation record — v1.1.4

Date: 30 December 2026

## Test suite

Environment: CPython 3.13.14 (64-bit Windows), pytest 9.2.0 (the build virtualenv recorded in requirements-build-lock.txt).

```text
python -B -m pytest tests -p no:cacheprovider -q
191 passed in 14.89s
```

The suite includes parsing, IUPAC conversion, genotype-matrix construction, LD, AMOVA/WC84/HWE, genotype validation, all import/export formats, VCF, malformed-input handling, output isolation, ABIF QC states and frozen-package metadata, plus 9 focused checks in tests/test_reviewer_r2_fixes_v114.py covering D′ reference values (reviewer 10-individual example 0.375; example workbook all <= 1) and the QC rejected-state policy followed through generate_iupac_sequence() -> alignment -> create_genotype_matrix() -> build_population_analysis_inputs() (called samples 4 -> 3). End-to-end comparison on the 87 tilapia traces that pass the ABIF structural QC (of the 88 distributed traces, `36_15.41892_P1D2.ab1` is rejected in both v1.1.3 and v1.1.4) confirms zero genotype differences across all 870 cells (868 called, 2 missing) relative to v1.1.3.

## Distributed data

- 101 of the 102 `.ab1` files under `examples/` parse with the custom reader; `36_15.41892_P1D2.ab1` is rejected by the ABIF structural QC (PLOC.2 positions are not strictly increasing) in both v1.1.3 and v1.1.4, and is therefore absent from a fresh genotype matrix.
- The archived 88 × 10 tilapia genotype matrix has 880 genotype cells, of which 878 are called and 2 are `--`; it was generated before the ABIF structural QC gate was introduced, so a fresh run yields 87 samples × 10 SNPs = 870 cells (868 called, 2 missing).
- The six AMOVA representatives are SNP_62, SNP_231, SNP_400, SNP_414, SNP_417 and SNP_720.

## Executable

- Built with PyInstaller 6.21.0 on CPython 3.13.14 as a one-file Windows GUI executable.
- The application starts and displays `ABI-SNP Analyzer v1.1.4`.
- The executable archive contains `versions.json` and reports the tested dependency versions in `analysis_metadata.json`.

## Limits of this validation

- The build was not run through a full 87-sample (870-cell) MUSCLE/BLAST workflow as part of this packaging step.
- External R, Arlequin and HardyWeinberg checks are documented from archived results; the R reader commands are in `validation/README.md`.
- The executable is not Authenticode-signed.

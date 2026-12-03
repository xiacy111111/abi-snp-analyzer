# Validation record — v1.1.3

Date: 2 December 2026

## Test suite

Environment: CPython 3.11.9 (64-bit Windows), pytest 9.1.1.

```text
python -B -m pytest tests -p no:cacheprovider -q
182 passed in 9.35s
```

The suite includes parsing, IUPAC conversion, genotype-matrix construction, LD, AMOVA/WC84/HWE, genotype validation, all import/export formats, VCF, malformed-input handling, output isolation, ABIF QC states and frozen-package metadata.

## Distributed data

- 102/102 `.ab1` files under `examples/` are valid ABIF files and parse with the custom reader.
- The archived 88 × 10 tilapia genotype matrix has 880 genotype cells, of which 878 are called and 2 are `--`.
- The six AMOVA representatives are SNP_62, SNP_231, SNP_400, SNP_414, SNP_417 and SNP_720.

## Executable

- Built with PyInstaller 6.22.2 as a one-file Windows GUI executable.
- The application starts and displays `ABI-SNP Analyzer v1.1.3`.
- The executable archive contains `versions.json` and report the tested dependency versions in `analysis_metadata.json`.

## Limits of this validation

- The build was not run through a full 88-sample MUSCLE/BLAST workflow as part of this packaging step.
- External R, Arlequin and HardyWeinberg checks are documented from archived results; the R reader commands are in `validation/README.md`.
- The executable is not Authenticode-signed.

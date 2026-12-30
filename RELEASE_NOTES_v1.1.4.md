# ABI-SNP Analyzer v1.1.4

Released 30 December 2026.

## Windows build

`ABI_SNP_Analyzer_v1.1.4.exe`

Size: 80,523,191 bytes.

SHA-256:

```text
a50b32b1cf021551faac327d3626b1c77f6870c48bcda3c2eaec672b408b3374
```

Built with CPython 3.13.14, PyInstaller 6.21.0, NumPy 2.5.1, pandas 3.0.3, SciPy 1.18.0, Matplotlib 3.11.1, Biopython 1.87, openpyxl 3.1.5 and Pillow 12.3.0 This is the environment recorded in `versions.json` and `requirements-build-lock.txt`; the CPython 3.11.9 / PyInstaller 6.22.2 figures quoted in earlier drafts belonged to the v1.1.3 build environment. The executable is unsigned; Windows may show an unknown-publisher warning.

The executable was built from the same source before the documentation update; no code changed after the build.

MUSCLE 3.8.31 (or MUSCLE 5) must be installed separately. BLAST+ is optional.

## Changes from v1.1.3

- **LD D′ normalisation corrected (Reviewer 1, Revision 2, Q2).** The two
  Lewontin D′ denominator branches in `linkage_analysis.py` were interchanged and
  the negative branch carried a spurious sign, giving |D′| > 1 (1.5 on the
  reviewer's 10-individual example; up to ~20.5 in the example workbook) or a
  clipped 1.0 in v1.1.3. Both branches now use the correct positive denominators,
  so D′ follows the sign of D and |D′| <= 1 by construction. The reviewer's
  example returns 0.375 and all 90 within-population pairwise workbook estimates
  are <= 1. Pairwise dosage r² and all downstream analyses are unchanged.
- **Rejected QC states propagated to the final genotype matrix (Reviewer 1,
  Revision 2, Q1).** `generate_iupac_sequence()` now uses the same authoritative
  peak classifier as `basecall()`: `low_quality`, `no_signal`, `false_peak` and
  `ambiguous_3plus_peaks` are masked to `N` (missing) in the IUPAC consensus,
  never retained as callable instrument bases. The main script passes the same
  `sigratio` and `minimum_base_quality` to both paths and records rejected-state
  counts in the analysis metadata for QC traceability.
- v1.1.3 changes are retained: strict genotype import, run isolation,
  similarity-excluded sequence handling, WC84 singleton accounting, signed AMOVA
  components, ABIF structural QC, editable MUSCLE/BLAST paths and frozen-build
  metadata.

## Validation

- Full test suite: 191 passing tests, including 9 new focused checks in
  `tests/test_reviewer_r2_fixes_v114.py` for D′ reference values and the QC
  rejected-state policy followed through to the genotype matrix and population
  analysis inputs.
- End-to-end comparison on the 87 tilapia traces that pass the ABIF structural QC
  (of the 88 distributed traces, `36_15.41892_P1D2.ab1` is rejected in both v1.1.3
  and v1.1.4 because its PLOC.2 positions are not strictly increasing): v1.1.4
  produces the same 10 SNP columns and identical genotypes across all 870 cells
  (868 called, 2 missing) relative to v1.1.3, so the archived 880-cell matrix
  calls and population-genetic summaries are unaffected.
- 101 of the 102 distributed ABIF files parse with the custom reader;
  `36_15.41892_P1D2.ab1` is rejected by the ABIF structural QC (PLOC.2 positions
  are not strictly increasing) in both v1.1.3 and v1.1.4 and is therefore absent
  from a fresh genotype matrix.
- External cross-checks remain those documented in Supplementary Table S2 and `validation/README.md`.

## Licence

ABI-SNP Analyzer is released under the MIT License. Third-party notices and full bundled-component licences are in `THIRD_PARTY_NOTICES.md` and `licenses/`.

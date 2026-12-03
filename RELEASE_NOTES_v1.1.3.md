# ABI-SNP Analyzer v1.1.3

Released 2 December 2026.

## Windows build

`ABI_SNP_Analyzer_v1.1.3.exe`

SHA-256 (GitHub Actions release asset; the local Windows build is da8b29fa... and differs only by build environment):

```text
a9eb20fd3b03d5933363804b3e2fdf67464c361c453f7e0a1c70aaf14917068f
```

Built with CPython 3.11.9, NumPy 2.4.6, pandas 3.0.5, SciPy 1.17.1, Matplotlib 3.11.1, Biopython 1.88, openpyxl 3.1.5 and PyInstaller 6.22.2. The executable is unsigned; Windows may show an unknown-publisher warning.

MUSCLE 3.8.31 (or MUSCLE 5) must be installed separately. BLAST+ is optional.

## Changes from v1.1.2

- Strict genotype import: half-missing calls are no longer converted to homozygous calls; malformed multi-allelic and numeric allele codes are rejected unless an explicit mapping is supplied.
- Run isolation: only files created by the current run are combined; duplicate input basenames are rejected; metadata exclude stale files and internal paths.
- Similarity-excluded sequences no longer enter consensus construction, coordinate mapping or BLAST input.
- LD D′ EM update corrected; D′ is constrained to [-1, 1]. The r² pruning path is unchanged.
- WC84 singleton-population accounting made internally consistent; AMOVA retains signed variance components.
- Heterozygote validation uses the union of loci across samples and does not count truth-missing calls as precision false positives.
- ABIF parsing rejects missing/invalid FWO_ and malformed PLOC, rejects missing/short PCON, ignores zero-intensity channels and uses deterministic consensus tie-breaking.
- Editable MUSCLE/BLAST paths are honoured, PATH lookup is supported, temporary alignment files are removed, and GUI default hints and labels match the implemented defaults.
- The frozen executable records build package versions from `versions.json`; licence texts accompany the binary.
- The full test suite contains 182 passing tests.

## Validation

- 102/102 distributed ABIF files parsed successfully.
- The 88-sample tilapia matrix and the published population-genetic summaries were re-checked against the archived outputs.
- External cross-checks remain those documented in Supplementary Table S2 and `validation/README.md`.

## Licence

ABI-SNP Analyzer is released under the MIT License. Third-party notices and full bundled-component licences are in `THIRD_PARTY_NOTICES.md` and `licenses/`.

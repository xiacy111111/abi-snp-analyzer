# Publishing v1.1.3 — status: PUBLISHED

Verified on 3 December 2026.

- Remote: https://github.com/xiacy111111/abi-snp-analyzer
- Branch `main`: `562b36eb0551791d2eda1ba0cce332d92ee7b137`
- Tag `v1.1.3`: `fbbbafbadc0f4b439804ad9755fcff35f8c74c5d` (annotated tag object `8212d0b2...`)
- Release: https://github.com/xiacy111111/abi-snp-analyzer/releases/tag/v1.1.3 (published, 3 assets)
- CI: Tests #10 and Release #2 are green.

## Release assets

| Asset | Source | SHA-256 |
|---|---|---|
| ABI_SNP_Analyzer_v1.1.3.exe | GitHub Actions build (`softprops/action-gh-release`) | `a9eb20fd3b03d5933363804b3e2fdf67464c361c453f7e0a1c70aaf14917068f` |
| ABI_SNP_Analyzer_v1.1.3_source.zip | GitHub Actions `git archive` of the release commit | `0495d9c990e6d261b97e316b6464e0e759f2d84284670a63e1395e6832edb34d` |
| SHA256SUMS.txt | GitHub Actions | see asset |

## Note on local versus CI builds

The local Windows build (`dist/ABI_SNP_Analyzer_v1.1.3.exe`) has SHA-256
`da8b29fa2acbdcd8e724c4d5d75df2d950995ad5efa99227cb9be69a8b1ffbdc` and was used for the GUI screenshot
and the 182-test local run. The published Release binary is a CI build of the same source tree, so the two
binaries differ in bytes and hash even though the code is identical. `SHA256SUMS.txt` attached to the Release
is authoritative for the downloadable asset.

## Tag versus main

The published tag `v1.1.3` is frozen. `main` carries two CI-only additions made after tagging
(`.github/workflows/release-v1.1.3.yml` and the PyInstaller install line in `tests.yml`). Application source
files are identical between the tag and `main`.

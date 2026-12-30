# Publishing v1.1.4

ABI-SNP Analyzer v1.1.4 is published in the public repository and tagged `v1.1.4`:

- Source at the tag: https://github.com/xiacy111111/abi-snp-analyzer/tree/v1.1.4
- Release page: https://github.com/xiacy111111/abi-snp-analyzer/releases/tag/v1.1.4

## Release assets

Attach the following files; the first three are listed in `SHA256SUMS.txt`:

- `ABI_SNP_Analyzer_v1.1.4.exe`
- `ABI_SNP_Analyzer_v1.1.4_source.zip`
- `SHA256SUMS.txt`
- `RELEASE_NOTES_v1.1.4.md`, `CHANGELOG.md`, `CITATION.cff`, `LICENSE`, `THIRD_PARTY_NOTICES.md`, `User_Manual_EN.docx`, `User_Manual_CN.docx`

Use `RELEASE_NOTES_v1.1.4.md` as the release description.

## Verification checklist

- The source archive expands to `abi-snp-analyzer-v1.1.4/` (187 files) and matches the tree of tag `v1.1.4`.
- Every entry in `SHA256SUMS.txt` matches the corresponding asset.
- The executable starts and shows `ABI-SNP Analyzer v1.1.4`.
- `examples/tilapia` holds 88 `.ab1` files and `examples/rice` holds 14.
- `python -m pytest tests` passes (191 tests).

Published tags are not moved or force-updated.

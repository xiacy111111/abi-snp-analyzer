# Publishing v1.1.3

The local repository is committed and tagged `v1.1.3`, but it has no Git remote configured and no GitHub credentials were used in this workspace. The manuscript and response currently point to:

- `https://github.com/xiacy111111/abi-snp-analyzer/releases/tag/v1.1.3`
- `https://github.com/xiacy111111/abi-snp-analyzer/tree/v1.1.3/examples`

Those URLs will return 404 until the following steps are completed.

## 1. Add the remote and push the commit and tag

```powershell
cd C:\Users\13650\Desktop\ABI-SNP-Analyzer-v1.1.3
git remote add origin https://github.com/xiacy111111/abi-snp-analyzer.git
git push -u origin master
git push origin v1.1.3
```

If the default branch is `main`, use `git branch -M main` before the push and adjust the branch name.

## 2. Create the GitHub release

Create release `v1.1.3` from tag `v1.1.3` and attach:

- `C:\Users\13650\Desktop\ABI_SNP_Analyzer_v1.1.3_release\ABI_SNP_Analyzer_v1.1.3.exe`
- `C:\Users\13650\Desktop\ABI_SNP_Analyzer_v1.1.3_release\ABI_SNP_Analyzer_v1.1.3_source.zip`
- `SHA256SUMS.txt`

Use `RELEASE_NOTES_v1.1.3.md` as the release description.

## 3. Verify

- Open both URLs above.
- Compare the release asset SHA-256 with `SHA256SUMS.txt`.
- Confirm the EXE starts and shows `ABI-SNP Analyzer v1.1.3`.
- Confirm `examples/tilapia` contains 88 `.ab1` files and `examples/rice` contains 14.

Do not move or force-update the published tag after submission.

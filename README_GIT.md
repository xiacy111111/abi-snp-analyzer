# Git 上传说明 — ABI-SNP Analyzer v1.1.4

本目录是 v1.1.4 的干净源码发布包，可直接作为 Git 仓库根目录上传。

## 目录内容

| 类别 | 文件 | 说明 |
|---|---|---|
| 主程序 | `abi_to_snp_analyzer_v1.1.4.py` | GUI + ABIF 解析 + 流程编排入口 |
| 核心模块 | `chromatogram.py`, `population_genetics.py`, `snp_format_io.py`, `linkage_analysis.py`, `heterozygote_validation.py` | 5 个依赖模块，均已验证可导入 |
| 依赖 | `requirements.txt` | numpy/pandas/scipy/matplotlib/Pillow/biopython/openpyxl/pytest |
| 文档 | `README.md`, `User_Manual_CN.{md,docx}`, `User_Manual_EN.{md,docx}`, `CHANGELOG.md`, `CONTRIBUTING.md` | 使用与贡献说明 |
| 元数据 | `LICENSE`, `CITATION.cff`, `THIRD_PARTY_NOTICES.md`, `version_info.txt` | 许可、引用、第三方声明、Windows 版本资源 |
| 构建 | `ABI_SNP_Analyzer_v1.1.4.spec` | PyInstaller 构建配置（可选，用于重建 exe） |
| 测试 | `tests/`（10 个 `test_*.py` 文件，191 项断言用例） | pytest 单元测试 |
| 示例数据 | `examples/tilapia/`(88 .ab1), `examples/rice/`(14 .ab1), `examples/genotype_matrix-2.xlsx` | 论文验证数据 |
| CI | `.github/workflows/tests.yml` | GitHub Actions（Windows，Python 3.11 与 3.13，全量测试并构建 EXE） |
| Git | `.gitignore` | 已排除缓存/exe/大基因组/运行时输出 |

## 已做的一致性修正

- `version_info.txt` 的 `filevers`/`prodvers` 由错误的 `(1,1,0,0)` 修正为 `(1,1,4,0)`，与 StringFileInfo 的 `1.1.4` 一致。
- `.gitignore` 为验证矩阵 `examples/genotype_matrix-2.xlsx` 增加例外，确保随仓库上传。

## 上传到 GitHub

目标仓库（来自 CITATION.cff）：
`https://github.com/xiacy111111/abi-snp-analyzer`

### 方法一：一键脚本（推荐）

双击运行 `git_upload.bat`（Windows）。脚本会：
1. `git init`（若尚未初始化）
2. `git add .` 并按 `.gitignore` 过滤
3. `git commit -m "Release v1.1.4: corrected Lewontin D-prime normalisation and QC rejected-state propagation"`
4. 提示设置 remote 并**询问是否 push**（默认不自动推送）

### 方法二：手动命令

```bash
cd ABI-SNP-Analyzer-v1.1.4
git init
git add .
git commit -m "Release v1.1.4: corrected Lewontin D-prime normalisation and QC rejected-state propagation"
git remote add origin https://github.com/xiacy111111/abi-snp-analyzer.git
git branch -M main
git push -u origin main
```

### 打标签（可选，便于 Release）

```bash
git tag -a v1.1.4 -m "ABI-SNP Analyzer v1.1.4"
git push origin v1.1.4
```

## 注意事项

- **不要**把 `.exe`、`bin/*.exe`（muscle/blastn）、`genome/*.fna` 上传：体积大且已被 `.gitignore` 排除，应作为 GitHub Release 附件或单独提供。
- 首次 push 需要 GitHub 凭据（HTTPS 用 Personal Access Token，或改用 SSH）。
- 若目标仓库已存在且有历史，请不要在本目录重新 `git init` 后强推；应先 `git clone` 目标仓库再把本目录内容复制进去。

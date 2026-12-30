#!/usr/bin/env bash
# ABI-SNP Analyzer v1.1.4 - Git upload helper (Git Bash / Linux / macOS)
# Safe by default: init/add/commit only; push requires explicit confirmation.
cd "$(dirname "$0")" || exit 1
REPO="https://github.com/xiacy111111/abi-snp-analyzer.git"

echo "=== ABI-SNP Analyzer v1.1.4 Git upload ==="
command -v git >/dev/null 2>&1 || { echo "[ERROR] git not found"; exit 1; }

if [ ! -d .git ]; then
  echo "[1/4] Initializing repository..."; git init
else
  echo "[1/4] Repository already initialized."
fi

echo "[2/4] Staging files (respecting .gitignore)..."
git add .

echo "[3/4] Creating commit..."
git commit -m "Release v1.1.4: corrected Lewontin D-prime normalisation and QC rejected-state propagation" || echo "[NOTE] Nothing to commit."

echo "[4/4] Remote setup..."
if ! git remote get-url origin >/dev/null 2>&1; then
  git remote add origin "$REPO"; echo "Added remote: $REPO"
else
  echo "Remote origin already set."
fi
git branch -M main

echo; echo "Files staged:"; git status --short

read -r -p "Push to GitHub now? [y/N]: " ans
if [ "$ans" = "y" ] || [ "$ans" = "Y" ]; then
  git push -u origin main || echo "[ERROR] Push failed; check credentials/network."
else
  echo "Skipped push. Later: git push -u origin main"
fi

@echo off
chcp 65001 >nul
REM ============================================================
REM  ABI-SNP Analyzer v1.1.4 - Git upload helper (Windows)
REM  Safe by default: init/add/commit only; push requires confirm.
REM ============================================================
cd /d "%~dp0"
set REPO=https://github.com/xiacy111111/abi-snp-analyzer.git

echo.
echo === ABI-SNP Analyzer v1.1.4 Git upload ===
echo.

git --version >nul 2>&1
if errorlevel 1 (
  echo [ERROR] Git not found. Install Git for Windows first.
  pause
  exit /b 1
)

if not exist ".git" (
  echo [1/4] Initializing repository...
  git init
) else (
  echo [1/4] Repository already initialized.
)

echo [2/4] Staging files (respecting .gitignore)...
git add .

echo [3/4] Creating commit...
git commit -m "Release v1.1.4: corrected Lewontin D-prime normalisation and QC rejected-state propagation"
if errorlevel 1 (
  echo [NOTE] Nothing to commit or commit failed; check output above.
)

echo.
echo [4/4] Remote setup...
git remote get-url origin >nul 2>&1
if errorlevel 1 (
  git remote add origin %REPO%
  echo Added remote origin: %REPO%
) else (
  echo Remote origin already set.
)

git branch -M main

echo.
echo Files staged for upload:
git status --short

echo.
set /p DO_PUSH="Push to GitHub now? [y/N]: "
if /I "%DO_PUSH%"=="y" (
  echo Pushing to origin/main...
  git push -u origin main
  if errorlevel 1 (
    echo [ERROR] Push failed. Check credentials/network, then run: git push -u origin main
  ) else (
    echo Done. Consider: git tag -a v1.1.4 -m "v1.1.4" ^&^& git push origin v1.1.4
  )
) else (
  echo Skipped push. To push later, run: git push -u origin main
)

echo.
pause

@echo off
setlocal
cd /d "%~dp0"
title BioTaxonAI Streamlit App

echo ======================================================================
echo Starting BioTaxonAI: Automated Taxonomic Classification ^& Biodiversity
echo ======================================================================
echo.

if not exist ".venv\Scripts\streamlit.exe" (
    echo [ERROR] Virtual environment not found in .venv!
    echo Please run 'py -m venv .venv' and install requirements.
    pause
    exit /b 1
)

echo Launching Streamlit in browser...
".venv\Scripts\streamlit.exe" run app/streamlit_app.py

if %ERRORLEVEL% neq 0 (
    echo.
    echo [ERROR] Streamlit exited with error code %ERRORLEVEL%.
    pause
)

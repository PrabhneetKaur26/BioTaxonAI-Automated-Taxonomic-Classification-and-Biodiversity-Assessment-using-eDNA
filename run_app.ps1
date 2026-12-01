Set-Location -Path $PSScriptRoot

Write-Host "======================================================================" -ForegroundColor Cyan
Write-Host "Starting BioTaxonAI: Automated Taxonomic Classification & Biodiversity" -ForegroundColor Cyan
Write-Host "======================================================================" -ForegroundColor Cyan
Write-Host ""

$streamlitPath = Join-Path $PSScriptRoot ".venv\Scripts\streamlit.exe"

if (-not (Test-Path $streamlitPath)) {
    Write-Error "Virtual environment not found in .venv! Please run 'py -m venv .venv' and install requirements."
    Read-Host "Press Enter to exit"
    exit 1
}

Write-Host "Launching Streamlit in your default browser..." -ForegroundColor Green
& $streamlitPath run app/streamlit_app.py

param([string]$Python = 'python')
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
Push-Location -LiteralPath $root
try {
    if (-not (Get-Command $Python -ErrorAction SilentlyContinue)) { throw 'Python 3.12 bulunamadı. Python kurun veya -Python ile yolunu verin.' }
    & $Python -I -c "import sys; assert sys.version_info[:2]==(3,12), 'Python 3.12 gerekli'"
    if ($LASTEXITCODE -ne 0) { throw 'Python 3.12 doğrulanamadı.' }
    if (-not (Test-Path -LiteralPath .venv/Scripts/python.exe)) {
        & $Python -I -m venv .venv
        if ($LASTEXITCODE -ne 0) { throw 'Sanal ortam oluşturulamadı.' }
    }
    & .venv/Scripts/python.exe -I -m pip install -r requirements.txt
    if ($LASTEXITCODE -ne 0) { throw 'Bağımlılık kurulumu başarısız.' }
    & .venv/Scripts/python.exe -E scripts/setup_environment.py
    if ($LASTEXITCODE -ne 0) { throw 'Kurulum doğrulaması başarısız.' }
} finally {
    Pop-Location
}


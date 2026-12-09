# Launches the repaired project virtual environment.
$project = Split-Path -Parent $PSScriptRoot
$clinvarPython = Join-Path $project '.venv\Scripts\python.exe'
Remove-Item Env:PYTHONPATH -ErrorAction SilentlyContinue
$env:JUPYTER_PATH = Join-Path $project '.venv\share\jupyter'
$env:MPLCONFIGDIR = Join-Path $project 'logs\matplotlib-cache'
$env:JUPYTER_RUNTIME_DIR = Join-Path $project 'logs\jupyter-runtime'
$env:IPYTHONDIR = Join-Path $project 'logs\ipython'
$env:PYTHONUTF8 = '1'
$env:PYTHONDONTWRITEBYTECODE = '1'
Push-Location -LiteralPath $project
try {
    & $clinvarPython @args
    $clinvarExit = $LASTEXITCODE
} finally {
    Pop-Location
}
exit $clinvarExit



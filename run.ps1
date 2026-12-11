param(
    [string]$Alignment = "$PSScriptRoot/data/toy.fasta",
    [string]$OutputDirectory = "$PSScriptRoot/outputs/toy",
    [switch]$Verify,
    [switch]$Week3
)
$ErrorActionPreference = 'Stop'
$runtimePython = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
if (-not (Test-Path -LiteralPath $runtimePython)) {
    $runtimePython = Join-Path $env:USERPROFILE '.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'
}
if (-not (Test-Path -LiteralPath $runtimePython)) {
    $pythonCommand = Get-Command python -ErrorAction SilentlyContinue
    if (-not $pythonCommand) {
        throw 'Python was not found. Install Python and follow the README setup instructions.'
    }
    $runtimePython = $pythonCommand.Source
}
$localPackages = Join-Path (Split-Path $PSScriptRoot -Parent) '.python-packages'
if (Test-Path -LiteralPath $localPackages) {
    $env:PYTHONPATH = $localPackages + [IO.Path]::PathSeparator + $env:PYTHONPATH
}
$env:MPLCONFIGDIR = Join-Path $PSScriptRoot '.matplotlib'
if ($Verify) {
    & $runtimePython "$PSScriptRoot/verify.py"
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    & $runtimePython "$PSScriptRoot/verify_bootstrap.py"
} elseif ($Week3) {
    & $runtimePython "$PSScriptRoot/week3.py" "$PSScriptRoot/data/biological" --output "$PSScriptRoot/outputs/week3"
} else {
    & $runtimePython "$PSScriptRoot/pipeline.py" $Alignment --output $OutputDirectory
}
exit $LASTEXITCODE

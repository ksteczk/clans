$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$repoRoot = Resolve-Path (Join-Path $here "..\..")
$buildDir = Join-Path $here "_build"
New-Item -ItemType Directory -Force -Path $buildDir | Out-Null

Push-Location $here
try {
    xelatex -interaction=nonstopmode -halt-on-error -output-directory="$buildDir" main.tex | Out-Null
    if ($LASTEXITCODE -ne 0) { throw "XeLaTeX pass 1 failed with exit code $LASTEXITCODE" }
    xelatex -interaction=nonstopmode -halt-on-error -output-directory="$buildDir" main.tex | Out-Null
    if ($LASTEXITCODE -ne 0) { throw "XeLaTeX pass 2 failed with exit code $LASTEXITCODE" }
    xelatex -interaction=nonstopmode -halt-on-error -output-directory="$buildDir" main.tex
    if ($LASTEXITCODE -ne 0) { throw "XeLaTeX pass 3 failed with exit code $LASTEXITCODE" }
    $outPdf = Join-Path $buildDir "main.pdf"
    if (-not (Test-Path $outPdf)) {
        throw "Failed to produce $outPdf"
    }
    Copy-Item -Force $outPdf (Join-Path $repoRoot "CLANS_Encyclopedia.pdf")
    Write-Host "Successfully built CLANS_Encyclopedia.pdf"
} finally {
    Pop-Location
}

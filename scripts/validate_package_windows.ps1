$ErrorActionPreference = "Stop"

if (-not (Test-Path "DESCRIPTION")) {
    throw "Run this script from the lad-seir-calibration repository root."
}

$rscriptCommand = Get-Command Rscript.exe -ErrorAction SilentlyContinue
if ($null -eq $rscriptCommand) {
    $rscriptPath = Get-ChildItem "C:\Program Files\R\R-*\bin\Rscript.exe", "C:\Program Files\R\R-*\bin\x64\Rscript.exe" -ErrorAction SilentlyContinue |
        Sort-Object FullName -Descending |
        Select-Object -First 1 -ExpandProperty FullName
    if (-not $rscriptPath) {
        throw "Rscript.exe was not found. Install R before running package validation."
    }
} else {
    $rscriptPath = $rscriptCommand.Source
}

$rBin = Split-Path $rscriptPath -Parent
$env:Path = "$rBin;$env:Path"

$makeCommand = Get-Command make.exe -ErrorAction SilentlyContinue
if ($null -eq $makeCommand) {
    $makePath = Get-ChildItem "C:\rtools*\usr\bin\make.exe" -ErrorAction SilentlyContinue |
        Sort-Object FullName -Descending |
        Select-Object -First 1 -ExpandProperty FullName
    if (-not $makePath) {
        throw "Rtools was not found. Install the Rtools version corresponding to the installed R version."
    }
    $rtoolsUsrBin = Split-Path $makePath -Parent
    $rtoolsRoot = Split-Path (Split-Path $rtoolsUsrBin -Parent) -Parent
    $toolchainBin = Get-ChildItem "$rtoolsRoot\*\bin\gcc.exe" -ErrorAction SilentlyContinue |
        Select-Object -First 1 |
        ForEach-Object { Split-Path $_.FullName -Parent }
    $env:Path = "$rtoolsUsrBin;$toolchainBin;$env:Path"
}

& $rscriptPath install_packages.R --development
if ($LASTEXITCODE -ne 0) { throw "Dependency installation failed." }

& $rscriptPath scripts/validate_package.R
if ($LASTEXITCODE -ne 0) { throw "Package validation failed." }

Write-Host "ladseir validation completed successfully." -ForegroundColor Green

<#
pvcdo installer for Windows. No administrator rights needed.
  install.bat              viewer + command line
  install.bat -CliOnly     command line only
  install.bat -Uninstall
#>
param([switch]$CliOnly, [switch]$Uninstall)
$ErrorActionPreference = "Stop"

$Source  = $PSScriptRoot
$HomeDir = Join-Path $env:LOCALAPPDATA "pvcdo"
$Venv    = Join-Path $HomeDir "venv"
$Bin     = Join-Path $HomeDir "bin"
$VenvPy  = Join-Path $Venv "Scripts\python.exe"

function Get-UserPathParts {
    $p = [Environment]::GetEnvironmentVariable("Path", "User")
    if ($p) { return @($p -split ";" | Where-Object { $_ }) }
    return @()
}

if ($Uninstall) {
    if (Test-Path $HomeDir) { Remove-Item -Recurse -Force $HomeDir }
    $parts = Get-UserPathParts | Where-Object { $_ -ne $Bin }
    [Environment]::SetEnvironmentVariable("Path", ($parts -join ";"), "User")
    Write-Host "pvcdo removed."
    exit 0
}

# Find Python 3.10+ (the "py" launcher first, then python on PATH)
$Python = $null
$PythonArgs = @()
$check = "import sys; sys.exit(sys.version_info < (3, 10))"
foreach ($candidate in @(@("py", "-3"), @("python"), @("python3"))) {
    $exe = $candidate[0]
    $extra = @($candidate | Select-Object -Skip 1)
    if (-not (Get-Command $exe -ErrorAction SilentlyContinue)) { continue }
    try {
        & $exe @extra -c $check 2>$null
        if ($LASTEXITCODE -eq 0) { $Python = $exe; $PythonArgs = $extra; break }
    } catch { }
}
if (-not $Python) {
    Write-Error "Python 3.10 or newer not found. Install it from https://www.python.org/downloads/ and run this again."
}

if (Test-Path $Venv) { Remove-Item -Recurse -Force $Venv }
New-Item -ItemType Directory -Force -Path $HomeDir, $Bin | Out-Null
& $Python @PythonArgs -m venv $Venv
if ($LASTEXITCODE -ne 0) { Write-Error "Cannot create a virtual environment." }
& $VenvPy -m pip install --quiet --upgrade pip

function Install-Pvcdo($extras) {
    Write-Host "Installing pvcdo $extras ..."
    & $VenvPy -m pip install "$Source$extras" | Out-Host
    return ($LASTEXITCODE -eq 0)
}

$result = $null
if (-not $CliOnly) {
    if (Install-Pvcdo "[gui,formats]") { $result = "viewer and command line" }
    else { Write-Warning "The viewer could not be installed; trying the command line only." }
}
if (-not $result) {
    if (Install-Pvcdo "[formats]") { $result = "command line (no viewer)" }
    elseif (Install-Pvcdo "") { $result = "command line, NetCDF only" }
    else { Write-Error "Installation failed (see the pip messages above)." }
}

# GRIB and shapefiles: optional, so a failure here never costs you the rest
if ($result -ne "command line, NetCDF only") {
    if (-not (Install-Pvcdo "[grib]")) {
        Write-Warning "GRIB packages not installed; .grb files will not open."
    }
}
if ($result -eq "viewer and command line") {
    if (-not (Install-Pvcdo "[gis]")) {
        Write-Warning "GIS packages not installed; shapefile overlays will not work."
    }
}

# Small launchers, so that only pvcdo (not the whole environment) goes on PATH
Set-Content -Encoding Ascii (Join-Path $Bin "pvcdo.cmd") '@"%~dp0..\venv\Scripts\pvcdo.exe" %*'
Remove-Item -Force -ErrorAction SilentlyContinue (Join-Path $Bin "pvcdo-gui.cmd")
if ($result -eq "viewer and command line") {
    Set-Content -Encoding Ascii (Join-Path $Bin "pvcdo-gui.cmd") '@start "" "%~dp0..\venv\Scripts\pvcdo-gui.exe" %*'
}

$parts = Get-UserPathParts
if ($parts -notcontains $Bin) {
    [Environment]::SetEnvironmentVariable("Path", (($parts + $Bin) -join ";"), "User")
}
& (Join-Path $Venv "Scripts\pvcdo.exe") --help | Out-Null
if ($LASTEXITCODE -ne 0) { Write-Error "Installed, but pvcdo does not start." }
Write-Host "Installed: $result. Open a new terminal and type: pvcdo --help"

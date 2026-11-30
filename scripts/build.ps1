# Loads the x64 MSVC environment, then configures (if needed), builds and tests.
# Usage: powershell -NoProfile -ExecutionPolicy Bypass -File scripts/build.ps1 [-Preset msvc-debug] [-Configure] [-NoTest]
param(
    [string]$Preset = "msvc-release",
    [switch]$Configure,
    [switch]$NoTest
)
$ErrorActionPreference = "Stop"

$vswhere = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe"
$vs = & $vswhere -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
if (-not $vs) { throw "Visual Studio with C++ x64 tools not found" }

& "$vs\Common7\Tools\Launch-VsDevShell.ps1" -Arch amd64 -HostArch amd64 -SkipAutomaticLocation | Out-Null
Set-Location (Join-Path $PSScriptRoot "..")

if ($Configure -or -not (Test-Path "build\$Preset\CMakeCache.txt")) {
    cmake --preset $Preset
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
cmake --build --preset $Preset
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

if (-not $NoTest) {
    ctest --preset $Preset --output-on-failure
    exit $LASTEXITCODE
}

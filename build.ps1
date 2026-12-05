param(
    [string] $Zig = 'zig',
    [switch] $Test,
    [switch] $Msi,
    [string] $PrismSamples = ''
)

$ErrorActionPreference = 'Stop'
$sourceRoot = $PSScriptRoot
$distribution = Join-Path $sourceRoot 'dist'
$buildDir = Join-Path $sourceRoot 'build'
New-Item -ItemType Directory -Path $distribution -Force | Out-Null
New-Item -ItemType Directory -Path $buildDir -Force | Out-Null
$options = @('c++', '-target', 'x86_64-windows-gnu', '-std=c++20', '-DUNICODE', '-D_UNICODE', '-O2', '-municode')
$coreNames = @('project.cpp', 'prism_xml.cpp', 'prism_binary.cpp', 'analysis.cpp', 'analysis_extra.cpp', 'equation.cpp', 'example.cpp', 'plot.cpp', 'transform.cpp', 'script.cpp', 'frequency.cpp', 'tutorial.cpp', 'presets.cpp', 'animation.cpp')
$coreSources = $coreNames | ForEach-Object { Join-Path $sourceRoot "src/$_" }
$systemLibraries = @('-lole32', '-lxmllite', '-lshlwapi', '-lgdiplus', '-lgdi32', '-luuid')
$app = Join-Path $sourceRoot 'src/app.cpp'
$res = Join-Path $buildDir 'graphium.res'
$rcScript = Join-Path $sourceRoot 'scripts/make_icon_res.py'
if (Test-Path $rcScript) {
    & python $rcScript
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
}
[string[]]$extraInputs = if (Test-Path $res) { @($res) } else { @() }

$exePath = Join-Path $distribution 'Graphium.exe'
& $Zig @options '-Wl,--subsystem,windows' @coreSources $app @extraInputs -o $exePath @systemLibraries -lcomctl32 -lcomdlg32 -lshell32
if ($LASTEXITCODE) { exit $LASTEXITCODE }

$peBytes = [System.IO.File]::ReadAllBytes($exePath)
if ($peBytes.Length -lt 0x100 -or $peBytes[0] -ne 0x4D -or $peBytes[1] -ne 0x5A) {
    Write-Error "Invalid PE header in $exePath"
    exit 1
}
$eLfanew = [BitConverter]::ToInt32($peBytes, 0x3C)
if ($eLfanew -lt 0 -or ($eLfanew + 0x18 + 0x46) -gt $peBytes.Length -or [BitConverter]::ToUInt32($peBytes, $eLfanew) -ne 0x00004550) {
    Write-Error "Invalid PE signature in $exePath"
    exit 1
}
$optOffset = $eLfanew + 0x18
$optMagic = [BitConverter]::ToUInt16($peBytes, $optOffset)
if ($optMagic -ne 0x20B) {
    Write-Error "Expected PE32+ (0x20B) optional header in $exePath, got 0x$($optMagic.ToString('X'))"
    exit 1
}
$subsystem = [BitConverter]::ToUInt16($peBytes, $optOffset + 0x44)
if ($subsystem -ne 2) {
    Write-Error "Expected Windows GUI subsystem (2) in $exePath, got $subsystem"
    exit 1
}

if ($Msi) {
    & python (Join-Path $sourceRoot 'scripts/build_msi.py')
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
}

if ($Test) {
    $testSource = Join-Path $sourceRoot 'tests/core.cpp'
    $binary = Join-Path $distribution 'graphium_tests.exe'
    & $Zig @options -I (Join-Path $sourceRoot 'src') @coreSources $testSource -o $binary @systemLibraries
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
    if ($PrismSamples) { & $binary $PrismSamples } else { & $binary }
    exit $LASTEXITCODE
}

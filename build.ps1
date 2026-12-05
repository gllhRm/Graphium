param(
    [string] $Zig = 'zig',
    [switch] $Test,
    [string] $PrismSamples = ''
)

$ErrorActionPreference = 'Stop'
$sourceRoot = $PSScriptRoot
$distribution = Join-Path $sourceRoot 'dist'
New-Item -ItemType Directory -Path $distribution -Force | Out-Null
$options = @('c++', '-target', 'x86_64-windows-gnu', '-std=c++20', '-DUNICODE', '-D_UNICODE', '-O2', '-municode')
$coreNames = @('project.cpp', 'prism_xml.cpp', 'prism_binary.cpp', 'analysis.cpp', 'equation.cpp', 'example.cpp', 'plot.cpp', 'transform.cpp', 'script.cpp', 'frequency.cpp')
$coreSources = $coreNames | ForEach-Object { Join-Path $sourceRoot "src/$_" }
$systemLibraries = @('-lole32', '-lxmllite', '-lshlwapi', '-lgdiplus', '-lgdi32', '-luuid')
$app = Join-Path $sourceRoot 'src/app.cpp'

& $Zig @options -mwindows @coreSources $app -o (Join-Path $distribution 'Graphium.exe') @systemLibraries -lcomctl32 -lcomdlg32 -lshell32
if ($LASTEXITCODE) { exit $LASTEXITCODE }

if ($Test) {
    $testSource = Join-Path $sourceRoot 'tests/core.cpp'
    $binary = Join-Path $distribution 'graphium_tests.exe'
    & $Zig @options -I (Join-Path $sourceRoot 'src') @coreSources $testSource -o $binary @systemLibraries
    if ($LASTEXITCODE) { exit $LASTEXITCODE }
    if ($PrismSamples) { & $binary $PrismSamples } else { & $binary }
    exit $LASTEXITCODE
}

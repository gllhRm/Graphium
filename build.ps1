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
$coreNames = @('project.cpp', 'prism_xml.cpp', 'prism_binary.cpp', 'analysis.cpp', 'equation.cpp', 'example.cpp', 'plot.cpp', 'transform.cpp', 'script.cpp', 'frequency.cpp')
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

& $Zig @options '-Wl,--subsystem,windows' @coreSources $app @extraInputs -o (Join-Path $distribution 'Graphium.exe') @systemLibraries -lcomctl32 -lcomdlg32 -lshell32
if ($LASTEXITCODE) { exit $LASTEXITCODE }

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

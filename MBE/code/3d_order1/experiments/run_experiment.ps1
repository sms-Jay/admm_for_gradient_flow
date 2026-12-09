<# Build and run the C++ numerical suite from a VS Code task. #>
[CmdletBinding()]
param(
    [switch]$SS,
    [switch]$NSS,
    [switch]$Smoke,
    [ValidateSet('all', 'accuracy', 'coarsening', 'efficiency')]
    [string]$Category = 'all'
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$codeDirectory = Split-Path -Parent $PSScriptRoot
$domainDirectory = Split-Path -Parent (Split-Path -Parent $codeDirectory)
$variant = Split-Path -Leaf $codeDirectory
$buildDirectory = Join-Path $domainDirectory "build/$variant"
$docDirectory = Join-Path $domainDirectory "doc/$variant"
$resultsDirectory = if ($Smoke) { Join-Path $docDirectory 'checks/smoke' } else { Join-Path $docDirectory 'results' }
$threadCount = 16

function Find-Program {
    param([string]$Name, [string[]]$PreferredPaths)
    foreach ($candidate in $PreferredPaths) {
        if (Test-Path -LiteralPath $candidate -PathType Leaf) { return (Resolve-Path -LiteralPath $candidate).Path }
    }
    $command = Get-Command -Name $Name -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($null -ne $command) { return $command.Source }
    throw "Cannot find $Name. Update its path in experiments/run_experiment.ps1."
}

try {
    if ($SS -and $NSS) { throw 'Choose -SS, -NSS, or neither for both models.' }
    if ($Smoke -and $Category -notin @('all', 'efficiency')) {
        throw 'The smoke suite contains efficiency checks only.'
    }
    $pythonProgram = Find-Program 'python' @('H:\Python\python.exe')
    $cmakeProgram = Find-Program 'cmake' @('G:\CMake\bin\cmake.exe')
    $compilerDirectory = 'H:\MinGW\mingw64\bin'
    if (Test-Path -LiteralPath $compilerDirectory -PathType Container) {
        $env:PATH = "$compilerDirectory;$env:PATH"
    }
    & $pythonProgram -c 'import numpy, scipy'
    if ($LASTEXITCODE -ne 0) { throw 'Python requires NumPy and SciPy.' }
    $configureArguments = @('-S', $codeDirectory, '-B', $buildDirectory,
                            '-DCMAKE_BUILD_TYPE=Release', '-DMBE_ENABLE_OPENMP=ON')
    if (-not (Test-Path -LiteralPath (Join-Path $buildDirectory 'CMakeCache.txt'))) {
        $compilerProgram = Find-Program 'g++' @('H:\MinGW\mingw64\bin\g++.exe')
        $makeProgram = Find-Program 'mingw32-make' @('H:\MinGW\mingw64\bin\mingw32-make.exe')
        $configureArguments += @('-G', 'MinGW Makefiles', "-DCMAKE_CXX_COMPILER=$compilerProgram",
                                 "-DCMAKE_MAKE_PROGRAM=$makeProgram")
    }
    Write-Host '[1/2] Building the three-dimensional C++ solver...'
    & $cmakeProgram @configureArguments
    if ($LASTEXITCODE -ne 0) { throw 'CMake configuration failed.' }
    & $cmakeProgram --build $buildDirectory --config Release --target mbe3d --parallel $threadCount
    if ($LASTEXITCODE -ne 0) { throw 'C++ compilation failed.' }
    $model = if ($SS) { 'SS' } elseif ($NSS) { 'NSS' } else { 'all' }
    $driverArguments = @('-B', (Join-Path $PSScriptRoot 'run_experiments.py'), '--run', '--resume',
                         '--model', $model, '--category', $Category,
                         '--threads', $threadCount, '--results', $resultsDirectory)
    if ($Smoke) { $driverArguments += '--smoke' }
    Write-Host "[2/2] Running $model / $Category configurations; finished runs are reused..."
    & $pythonProgram @driverArguments
    if ($LASTEXITCODE -ne 0) { throw 'The numerical batch did not complete; checkpoints and completed records were retained.' }
    Write-Host "Numerical runs finished. Data: $resultsDirectory\data.mat"
} catch {
    Write-Error -Message $_.Exception.Message -ErrorAction Continue
    exit 1
}

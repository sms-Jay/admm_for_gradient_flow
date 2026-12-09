<# Build and run the selected C++ numerical suite from a VS Code task. #>
[CmdletBinding()]
param(
    [switch]$SS,
    [switch]$NSS,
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
$resultsDirectory = Join-Path $docDirectory 'results'
$threadCount = 16

function Find-Program {
    param(
        [string]$Name,
        [string[]]$PreferredPaths
    )

    foreach ($candidate in $PreferredPaths) {
        if (Test-Path -LiteralPath $candidate -PathType Leaf) {
            return (Resolve-Path -LiteralPath $candidate).Path
        }
    }

    $command = Get-Command -Name $Name -CommandType Application -ErrorAction SilentlyContinue |
        Select-Object -First 1
    if ($null -ne $command) {
        return $command.Source
    }

    throw "Cannot find $Name. Update its preferred path in experiments/run_experiment.ps1."
}

function Test-BatchCompleted {
    param(
        [string]$PythonProgram,
        [string]$Priority,
        [string[]]$Filters
    )

    $inspection = @'
import json
import sys
from pathlib import Path
import numpy as np
from scipy.io import loadmat
sys.path.insert(0, sys.argv[1])
from manifest import build_manifest

data_file = Path(sys.argv[2]) / 'data.mat'
if not data_file.is_file():
    print('pending')
    raise SystemExit(0)
data = loadmat(data_file, simplify_cells=True,
               variable_names=['run_index', 'metadata_json'])
index = data.get('run_index', {})
statuses = dict(zip(np.atleast_1d(index.get('run_id', [])),
                    np.atleast_1d(index.get('status', []))))
metadata = json.loads(str(data.get('metadata_json', '{}')))
recorded = {item['run_id']: item['parameters']
            for item in metadata.get('declared_manifest', [])}
filters = {'--case': [], '--study': [], '--run-id': []}
arguments = sys.argv[4:]
for i in range(0, len(arguments), 2):
    filters[arguments[i]].append(arguments[i + 1])
limit = {'P0': 0, 'P1': 1, 'P2': 2, 'all': 2}[sys.argv[3]]
selected = [run for run in build_manifest()
            if int(run.priority[1]) <= limit
            and (not filters['--case'] or run.case_id in filters['--case'])
            and (not filters['--study'] or run.study_id in filters['--study'])
            and (not filters['--run-id'] or run.run_id in filters['--run-id'])]
def same_parameters(run):
    previous = {k: v for k, v in recorded.get(run.run_id, {}).items()
                if k != 'num_threads'}
    requested = {k: v for k, v in run.parameters.items() if k != 'num_threads'}
    return previous == requested
complete = selected and all(statuses.get(run.run_id) == 'completed'
                            and same_parameters(run) for run in selected)
print('completed' if complete else 'pending')
'@
    $state = & $PythonProgram -B -c $inspection (Join-Path $codeDirectory 'experiments') `
        $resultsDirectory $Priority @Filters
    return $LASTEXITCODE -eq 0 -and $state -eq 'completed'
}

try {
    if ($SS -and $NSS) { throw 'Choose -SS, -NSS, or neither for both models.' }
    foreach ($jobName in @('active_job.json', 'remaining_job.json')) {
        $jobFile = Join-Path $buildDirectory $jobName
        if (-not (Test-Path -LiteralPath $jobFile -PathType Leaf)) { continue }
        $job = Get-Content -LiteralPath $jobFile -Raw | ConvertFrom-Json
        $properties = @($job.PSObject.Properties.Name)
        if ('process_id' -notin $properties -or 'started_at_utc' -notin $properties) { continue }
        $jobProcess = Get-Process -Id $job.process_id -ErrorAction SilentlyContinue
        if ($null -ne $jobProcess -and $jobProcess.Id -ne $PID `
                -and $jobProcess.StartTime.ToUniversalTime().ToString('o') -eq $job.started_at_utc) {
            Write-Host 'An experiment is already running; no duplicate calculation was started.'
            exit 0
        }
    }
    $pythonProgram = Find-Program 'python' @('H:\Python\python.exe')
    $cmakeProgram = Find-Program 'cmake' @('G:\CMake\bin\cmake.exe')
    $compilerDirectory = 'H:\MinGW\mingw64\bin'
    if (Test-Path -LiteralPath $compilerDirectory -PathType Container) {
        $env:PATH = "$compilerDirectory;$env:PATH"
    }
    & $pythonProgram -c 'import numpy, scipy'
    if ($LASTEXITCODE -ne 0) { throw 'Python needs NumPy and SciPy.' }

    Write-Host '[1/2] Building the C++ experiment program...'
    $configure = @('-S', $codeDirectory, '-B', $buildDirectory,
                   '-DCMAKE_BUILD_TYPE=Release', '-DMBE_ENABLE_OPENMP=ON')
    if (-not (Test-Path -LiteralPath (Join-Path $buildDirectory 'CMakeCache.txt'))) {
        $compiler = Find-Program 'g++' @('H:\MinGW\mingw64\bin\g++.exe')
        $make = Find-Program 'mingw32-make' @('H:\MinGW\mingw64\bin\mingw32-make.exe')
        $configure += @('-G', 'MinGW Makefiles', "-DCMAKE_CXX_COMPILER=$compiler",
                        "-DCMAKE_MAKE_PROGRAM=$make")
    }
    & $cmakeProgram @configure
    if ($LASTEXITCODE -ne 0) { throw 'CMake configuration failed.' }
    & $cmakeProgram --build $buildDirectory --config Release --target mbe2d_experiments --parallel $threadCount
    if ($LASTEXITCODE -ne 0) { throw 'C++ compilation failed.' }

    $suiteModel = if ($SS) { 'SS' } elseif ($NSS) { 'NSS' } else { 'all' }
    $category = $Category
    $selection = Get-Content -LiteralPath (Join-Path $PSScriptRoot 'selected_suite.json') -Raw | ConvertFrom-Json
    $filters = @(foreach ($modelName in @('SS', 'NSS')) {
        if ($suiteModel -ne 'all' -and $suiteModel -ne $modelName) { continue }
        $chosen = $selection.models.$modelName
        if ($category -in @('all', 'accuracy')) {
            foreach ($key in @('time', 'space', 'space_half_dt')) {
                foreach ($runId in $chosen.accuracy.$key) { '--run-id'; $runId }
            }
        }
        foreach ($study in @('coarsening', 'efficiency')) {
            if ($category -in @('all', $study)) {
                foreach ($item in $chosen.$study) { '--run-id'; $item.run_id }
            }
        }
    })
    Write-Host "[2/2] Completing the selected $suiteModel suite ($category)..."
    if (Test-BatchCompleted $pythonProgram 'all' $filters) {
        Write-Host 'Selected configurations are complete; reading the MAT bundle directly.'
    } else {
        $driver = @('-B', (Join-Path $PSScriptRoot 'run_experiments.py'), '--run',
                    '--results', $resultsDirectory, '--threads', $threadCount, '--resume',
                    '--priority', 'all', '--suite-model', $suiteModel, '--suite-category', $category)
        & $pythonProgram @driver
        if ($LASTEXITCODE -ne 0) {
            throw 'The selected suite did not complete; finished data were retained.'
        }
    }
    Write-Host "Numerical runs finished. Data: $resultsDirectory\data.mat"
} catch {
    Write-Error -Message $_.Exception.Message -ErrorAction Continue
    exit 1
}

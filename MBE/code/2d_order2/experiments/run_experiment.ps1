<# Build and run the selected second-order C++ MBE experiments from VS Code. #>
[CmdletBinding()]
param(
    [ValidateSet('all', 'SS', 'NSS')][string]$Model = 'all',
    [ValidateSet('all', 'accuracy', 'coarsening', 'efficiency')][string]$Category = 'accuracy',
    [string]$RunId = '',
    [switch]$List,
    [switch]$Smoke
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'manifest.ps1')

$codeDirectory = Split-Path -Parent $PSScriptRoot
$dimension = if ((Split-Path -Leaf $codeDirectory) -eq '2d_order2') { 2 } else { 3 }
$domainDirectory = Split-Path -Parent (Split-Path -Parent $codeDirectory)
$variant = Split-Path -Leaf $codeDirectory
$buildDirectory = Join-Path $domainDirectory "build/$variant"
$docDirectory = Join-Path $domainDirectory "doc/$variant"
$resultRoot = if ($Smoke) { Join-Path $docDirectory 'checks/smoke_suite' } else { Join-Path $docDirectory 'results' }
$executable = Join-Path $buildDirectory "mbe${dimension}d_order2.exe"
$allCases = @(Get-Order2Cases -Dimension $dimension -Smoke:$Smoke)
$selected = @($allCases | Where-Object {
    ($Model -eq 'all' -or $_.model -eq $Model) -and
    ($Smoke -or $Category -eq 'all' -or $_.category -eq $Category) -and
    (-not $RunId -or $_.id -eq $RunId)
})

function Find-Program {
    param([string]$Name, [string[]]$Preferred)
    foreach ($path in $Preferred) {
        if (Test-Path -LiteralPath $path -PathType Leaf) {
            return (Resolve-Path -LiteralPath $path).Path
        }
    }
    $program = Get-Command -Name $Name -CommandType Application -ErrorAction SilentlyContinue |
        Select-Object -First 1
    if ($null -ne $program) { return $program.Source }
    throw "Cannot find $Name."
}

function Number {
    param([double]$Value)
    return $Value.ToString('G17', [cultureinfo]::InvariantCulture)
}

try {
    if ($selected.Count -eq 0) { throw 'No matching experiment in the selected suite.' }
    if ($List) {
        $selected | Sort-Object model, category, study, n, tau, method |
            Select-Object id, model, category, study, method, n, tau, epsilon, T |
            Format-Table -AutoSize
        Write-Host "$($selected.Count) configurations selected."
        exit 0
    }

    $cmake = Find-Program 'cmake' @('G:\CMake\bin\cmake.exe')
    $compiler = Find-Program 'g++' @('H:\MinGW\mingw64\bin\g++.exe')
    $make = Find-Program 'mingw32-make' @('H:\MinGW\mingw64\bin\mingw32-make.exe')
    $compilerDirectory = Split-Path -Parent $compiler
    $env:PATH = "$compilerDirectory;$env:PATH"
    $configure = @('-S', $codeDirectory, '-B', $buildDirectory,
                   '-DCMAKE_BUILD_TYPE=Release', '-DMBE_ENABLE_OPENMP=ON')
    if (-not (Test-Path -LiteralPath (Join-Path $buildDirectory 'CMakeCache.txt'))) {
        $configure += @('-G', 'MinGW Makefiles', "-DCMAKE_CXX_COMPILER=$compiler",
                        "-DCMAKE_MAKE_PROGRAM=$make")
    }
    Write-Host "[1/2] Building mbe${dimension}d_order2..."
    & $cmake @configure
    if ($LASTEXITCODE -ne 0) { throw 'CMake configuration failed.' }
    & $cmake --build $buildDirectory --config Release --target "mbe${dimension}d_order2" --parallel 16
    if ($LASTEXITCODE -ne 0) { throw 'C++ build failed.' }

    New-Item -ItemType Directory -Force -Path $resultRoot | Out-Null
    $allCases | Export-Csv -LiteralPath (Join-Path $resultRoot 'plan.csv') -NoTypeInformation -Encoding UTF8
    Write-Host "[2/2] Running $($selected.Count) selected configurations..."
    $position = 0
    foreach ($run in $selected) {
        $position++
        $directory = Join-Path (Join-Path $resultRoot 'runs') $run.id
        $report = Join-Path $directory 'diagnostics.csv'
        $checkpoint = Join-Path $directory 'checkpoint.bin'
        $resume = $false
        if (Test-Path -LiteralPath $report -PathType Leaf) {
            $last = Import-Csv -LiteralPath $report | Select-Object -Last 1
            $expected = [int][math]::Round($run.T / $run.tau)
            if ($null -ne $last -and [int]$last.step -eq $expected -and $last.accepted -eq '1') {
                Write-Host "[$position/$($selected.Count)] $($run.id): complete, reused."
                continue
            }
            if (-not (Test-Path -LiteralPath $checkpoint -PathType Leaf)) {
                throw "$($run.id): incomplete output has no checkpoint. Inspect $directory."
            }
            $resume = $true
        }
        $arguments = @(
            '--model', $run.model, '--beta', (Number $run.beta),
            '--method', $run.method, '--rho', (Number $run.rho),
            '--Nx', [string]$run.n, '--Ny', [string]$run.n,
            '--Lx', (Number $run.length), '--Ly', (Number $run.length),
            '--epsilon', (Number $run.epsilon),
            '--tau', (Number $run.tau), '--T', (Number $run.T),
            '--source', $run.source, '--initial_condition', $run.initial_condition,
            '--num_threads', [string]$run.threads,
            '--checkpoint_every', [string]$run.checkpoint_every,
            '--snapshot_every', [string]$run.snapshot_every,
            '--inner_history_step', [string]$run.inner_history_step,
            '--admm_atol', '1e-11', '--admm_rtol', '1e-9',
            '--pde_atol', '1e-11', '--pde_rtol', '1e-9',
            '--max_admm_iter', '20000',
            '--output', $directory
        )
        if ($dimension -eq 3) {
            $arguments += @('--Nz', [string]$run.n, '--Lz', (Number $run.length))
        }
        if ($resume) { $arguments += @('--resume', 'true') }
        Write-Host "[$position/$($selected.Count)] $($run.id): $(if ($resume) { 'resuming' } else { 'starting' })."
        & $executable @arguments
        if ($LASTEXITCODE -ne 0) {
            throw "$($run.id) failed. Accepted records and checkpoint remain in $directory."
        }
    }
    Write-Host "Selected numerical runs complete: $resultRoot"
    Write-Host 'Use the matching MATLAB plot task after the desired categories finish.'
} catch {
    Write-Error -Message $_.Exception.Message -ErrorAction Continue
    exit 1
}

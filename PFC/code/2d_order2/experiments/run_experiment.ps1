[CmdletBinding()]
param(
    [ValidateSet('all','accuracy','efficiency','coarsening')][string]$Category = 'accuracy',
    [string]$RunId = '',
    [switch]$Smoke,
    [switch]$List
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$codeDirectory = Split-Path -Parent $PSScriptRoot
$domainDirectory = Split-Path -Parent (Split-Path -Parent $codeDirectory)
$variant = Split-Path -Leaf $codeDirectory
$buildDirectory = Join-Path $domainDirectory "build/$variant"
$docDirectory = Join-Path $domainDirectory "doc/$variant"
$resultRoot = if ($Smoke) { Join-Path $docDirectory 'checks/smoke_suite' } else { Join-Path $docDirectory 'results' }

function New-Case {
    param($Id, $Study, $Method, $N, $Length, $Tau, $FinalTime, $Initial, $Source, $Epsilon = 0.25)
    [pscustomobject]@{
        id=$Id; study=$Study; method=$Method; n=$N; length=$Length
        tau=$Tau; T=$FinalTime; initial=$Initial; source=$Source
        pfc_epsilon=$Epsilon; rho=1.0; mean=-0.25; mobility=1.0
    }
}

$cases = @(
    if ($Smoke) {
        foreach ($method in @('ADMM','ADMM_J','PSD')) {
            New-Case "smoke_$method" 'smoke' $method 12 (2*[math]::PI) 0.02 0.04 'smooth' 'none'
        }
    } else {
        foreach ($steps in @(20,40,80,160)) {
            New-Case "time_$steps" 'accuracy' 'ADMM' 32 (2*[math]::PI) (1.0/$steps) 1.0 'mms' 'mms'
        }
        foreach ($n in @(64,128,256)) {
            foreach ($tau in @(0.1,0.5,1.0)) {
                foreach ($method in @('ADMM','ADMM_J','PSD')) {
                    $label = $tau.ToString('0.0', [cultureinfo]::InvariantCulture).Replace('.','p')
                    New-Case ("eff_{0}_{1}_{2}" -f $n,$label,$method) 'efficiency' $method $n (32*[math]::PI) $tau (2*$tau) 'smooth' 'none'
                }
            }
        }
        foreach ($epsilon in @(0.15,0.25,0.35)) {
            $label = $epsilon.ToString('0.00', [cultureinfo]::InvariantCulture).Replace('.','p')
            New-Case "coarsening_$label" 'coarsening' 'ADMM_J' 128 (32*[math]::PI) 0.1 20.0 'random_modes' 'none' $epsilon
        }
    }
)
$selected = @($cases | Where-Object {
    ($Smoke -or $Category -eq 'all' -or $_.study -eq $Category) -and (-not $RunId -or $_.id -eq $RunId)
})
if ($selected.Count -eq 0) { throw 'No matching PFC experiment.' }
if ($List) {
    $selected | Format-Table id,method,n,tau,T,pfc_epsilon -AutoSize
    exit 0
}

function Find-Program {
    param([string]$Name, [string]$Preferred)
    if (Test-Path -LiteralPath $Preferred) { return $Preferred }
    $program = Get-Command $Name -CommandType Application -ErrorAction SilentlyContinue
    if ($null -eq $program) { throw "Cannot find $Name." }
    return $program.Source
}
function Number {
    param([double]$Value)
    return $Value.ToString('G17', [cultureinfo]::InvariantCulture)
}
$cmake = Find-Program 'cmake' 'G:\CMake\bin\cmake.exe'
$compiler = Find-Program 'g++' 'H:\MinGW\mingw64\bin\g++.exe'
$make = Find-Program 'mingw32-make' 'H:\MinGW\mingw64\bin\mingw32-make.exe'
$env:PATH = (Split-Path -Parent $compiler) + ';' + $env:PATH
$configure = @('-S',$codeDirectory,'-B',$buildDirectory,'-DCMAKE_BUILD_TYPE=Release','-DPFC_ENABLE_OPENMP=ON')
if (-not (Test-Path (Join-Path $buildDirectory 'CMakeCache.txt'))) {
    $configure += @('-G','MinGW Makefiles',"-DCMAKE_CXX_COMPILER=$compiler","-DCMAKE_MAKE_PROGRAM=$make")
}
& $cmake @configure
if ($LASTEXITCODE -ne 0) { throw 'PFC configuration failed.' }
& $cmake --build $buildDirectory --target pfc2d_order2 --parallel 16
if ($LASTEXITCODE -ne 0) { throw 'PFC build failed.' }
New-Item -ItemType Directory -Path $resultRoot -Force | Out-Null
$cases | Export-Csv (Join-Path $resultRoot 'plan.csv') -Encoding UTF8 -NoTypeInformation
foreach ($run in $selected) {
    $directory = Join-Path (Join-Path $resultRoot 'runs') $run.id
    $resume = 'false'
    if (Test-Path (Join-Path $directory 'diagnostics.csv')) {
        $last = Import-Csv (Join-Path $directory 'diagnostics.csv') | Select-Object -Last 1
        if ($last.accepted -eq '1' -and [int]$last.step -eq [int][math]::Round($run.T/$run.tau)) {
            Write-Host "$($run.id): complete, reused."
            continue
        }
        $resume = 'true'
    }
    $arguments = @(
        '--nx',[string]$run.n,'--ny',[string]$run.n,
        '--lx',(Number $run.length),'--ly',(Number $run.length),
        '--tau',(Number $run.tau),'--T',(Number $run.T),
        '--pfc_epsilon',(Number $run.pfc_epsilon),'--rho',(Number $run.rho),
        '--method',$run.method,'--initial_condition',$run.initial,'--source',$run.source,
        '--opt_atol',$(if ($run.study -eq 'accuracy') { '1e-11' } else { '1e-10' }),
        '--opt_rtol',$(if ($run.study -eq 'accuracy') { '1e-10' } else { '1e-8' }),
        '--num_threads','16','--inner_history_step','2',
        '--snapshot_every',[string]$(if ($Smoke -or $run.study -eq 'efficiency') { 1 } else { 10 }),
        '--frozen_target',$(if ($run.study -eq 'efficiency') { 'true' } else { 'false' }),
        '--resume',$resume,'--output',$directory
    )
    Write-Host "Running $($run.id)"
    & (Join-Path $buildDirectory 'pfc2d_order2.exe') @arguments
    if ($LASTEXITCODE -ne 0) { throw "$($run.id) failed; accepted checkpoint retained." }
}
Write-Host "Completed selected PFC experiments: $resultRoot"

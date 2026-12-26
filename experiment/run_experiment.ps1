[CmdletBinding()]
param(
    [ValidateSet('E1','E2','E2rho','E3','E3extend','E4','E4early','E4extend','E5','E6','E7','E8','E9','E10','all')]
    [string]$Experiment='E1',
    [string]$RunId='', [switch]$List, [switch]$Smoke,
    [switch]$Resume, # Kept for callers of the existing resume task. Both tasks now resume automatically.
    [switch]$BuildOnly, [ValidateRange(0,2147483647)][int]$StopAfter=0,
    [string]$RhoPolicyFile='', [string]$Results='',
    [ValidateSet('all','pilot','formal','paired','summarize')][string]$StudyPhase='all'
)
Set-StrictMode -Version Latest
$ErrorActionPreference='Stop'
if ($RunId -eq 'all') { $RunId='' }
$RunId=$RunId -replace 'ADMM[-_]S(?=_|$)','ADMM_J'
$root=if($Results){[IO.Path]::GetFullPath($Results)}elseif($Smoke){Join-Path $PSScriptRoot 'build/smoke_literature'}else{Join-Path $PSScriptRoot 'results'}

function Build-LocalExperiment([string]$Source, [string]$Build) {
    $cmake='G:\CMake\bin\cmake.exe'
    $compiler='H:\MinGW\mingw64\bin\g++.exe'
    $make='H:\MinGW\mingw64\bin\mingw32-make.exe'
    $env:PATH=(Split-Path -Parent $compiler)+';'+$env:PATH
    $configure=@('-S',$Source,'-B',$Build,'-DCMAKE_BUILD_TYPE=Release')
    if (-not(Test-Path (Join-Path $Build 'CMakeCache.txt'))) {
        $configure+=@('-G','MinGW Makefiles',"-DCMAKE_CXX_COMPILER=$compiler","-DCMAKE_MAKE_PROGRAM=$make")
    }
    & $cmake @configure
    if ($LASTEXITCODE) { throw 'CMake configure failed.' }
    & $cmake --build $Build --parallel 16
    if ($LASTEXITCODE) { throw 'Build failed.' }
}

if ($Experiment -in @('E9','E10')) {
    if ($RhoPolicyFile -or $StopAfter) {
        throw 'E9 and E10 use the penalties and trajectory lengths in the study plan.'
    }
    $studyBuild=Join-Path $PSScriptRoot 'build/solver_studies'
    $studyPython=(Get-Command python.exe -ErrorAction Stop).Source
    $studyArgs=@((Join-Path $PSScriptRoot 'scripts/run_solver_studies.py'),$Experiment,
                 '--results',$root,'--phase',$StudyPhase)
    if ($List) { $studyArgs += '--list' }
    if ($Smoke) { $studyArgs += '--smoke' }
    if ($RunId) { $studyArgs += @('--run-id',$RunId) }
    if ($BuildOnly -or (-not $List -and $StudyPhase -ne 'summarize')) {
        Build-LocalExperiment $PSScriptRoot $studyBuild
        $studyArgs += @('--executable',(Join-Path $studyBuild 'phase_experiment.exe'))
    }
    if ($BuildOnly) { return }
    . (Join-Path $PSScriptRoot 'manifest.ps1')
    $manifestJson=ConvertTo-Json -InputObject @(Get-ExperimentCases) -Depth 5 -Compress
    $manifestJson | & $studyPython @studyArgs
    if ($LASTEXITCODE) { throw "$Experiment did not complete all selected cases. See '$root/$Experiment'." }
    return
}

function Invoke-E4 {
    $caseId=if($RunId){$RunId}elseif($Smoke){'3d_nss_smoke'}else{'3d_nss'}
    if ($caseId -notin @('3d_nss','3d_nss_smoke') -or ($Smoke -and $caseId -ne '3d_nss_smoke')) {
        throw 'E4 uses RunId 3d_nss for the formal experiment and -Smoke for the local check.'
    }
    $config=Join-Path $PSScriptRoot "configs/mbe_coarsening/$caseId.cfg"
    $out=Join-Path $root "E4/$caseId"
    if ($List) {
        $settings=Get-Content -Raw -LiteralPath $config | ConvertFrom-StringData
        $tau=[double]::Parse($settings.tau,[cultureinfo]::InvariantCulture)
        $time=[double]::Parse($settings.T,[cultureinfo]::InvariantCulture)
        $steps=[int][math]::Round($time/$tau)
        [pscustomobject]@{
            Experiment='E4'; Case=$caseId; Model=$settings.model; Method=$settings.method
            Grid="$($settings.Nx) x $($settings.Ny) x $($settings.Nz)"
            Epsilon=$settings.epsilon; TimeStep=$tau; FinalTime=$time; Steps=$steps
            SnapshotEvery=$settings.snapshot_every; Seed=$settings.seed; Output=$out
        } | Format-List
        return
    }
    $source=Join-Path (Split-Path -Parent $PSScriptRoot) 'MBE/code/3d_order2'
    $build=Join-Path $PSScriptRoot 'build/mbe-e4'
    Build-LocalExperiment $source $build
    if ($BuildOnly) { return }
    New-Item -ItemType Directory -Force -Path $out | Out-Null
    $lock=[IO.File]::Open((Join-Path $out '.runner.lock'),'OpenOrCreate','ReadWrite','None')
    try {
        $checkpoint=Join-Path $out 'checkpoint.bin'
        $resuming=Test-Path -LiteralPath $checkpoint -PathType Leaf
        if (-not $resuming -and (Test-Path -LiteralPath (Join-Path $out 'diagnostics.csv'))) {
            throw "E4 has output with no checkpoint in '$out'. Choose a new -Results directory to start again."
        }
        $argsE4=@('--config',$config,'--output',$out,'--stop_after',[string]$StopAfter)
        if ($resuming) { $argsE4+=@('--resume','true') }
        & (Join-Path $build 'mbe3d_order2.exe') @argsE4
        if ($LASTEXITCODE) { throw "E4 failed. Diagnostics and any accepted checkpoint are in '$out'." }
    } finally { $lock.Dispose() }
}

if ($Experiment -eq 'E4') {
    Invoke-E4
    return
}
if ($Experiment -eq 'E7') {
    $runner=Join-Path (Split-Path -Parent $PSScriptRoot) 'PFC/code/3d_order2/experiments/run_experiment.ps1'
    $growthCases=if($RunId){$RunId}elseif($Smoke){'3d_smoke'}elseif($List){'3d','3d_dt025'}else{'3d'}
    foreach ($growthCase in $growthCases) {
        & $runner -GrowthCase $growthCase -GrowthResults $root -List:$List -BuildOnly:$BuildOnly -StopAfter $StopAfter
    }
    return
}
$includeE4=$Experiment -eq 'all' -and -not $RunId -and -not $Smoke
if ($StopAfter) { throw '-StopAfter is available for E4 and E7.' }
. (Join-Path $PSScriptRoot 'manifest.ps1')
$cases=@(Get-ExperimentCases -Smoke:$Smoke)
$caseGroups=@{}
foreach ($case in $cases) { $caseGroups[$case.id]=Get-ExperimentResultGroup $case.study }
if ($RunId) {
    $selected=@($cases | Where-Object id -eq $RunId)
} elseif ($Smoke) {
    $selected=$cases
} else {
    $selected=@(foreach ($candidate in $cases) {
        # Keep saved study tags intact when selecting the public experiment groups.
        $include=switch ($Experiment) {
            'all' {
                $candidate.study -notin @('E1extend','E1time_reference','E1solver_optional','E2','E3replay','E4early','E4extend') -and
                $candidate.role -ne 'reference_check'
            }
            'E1' {
                $candidate.study -in @('E1','E1reference','E1check','E1time_plot') -and
                $candidate.role -ne 'reference_check'
            }
            'E2' { $candidate.study -in @('E3','E3check','E2rho') }
            'E3' { $candidate.study -eq 'E4' }
            { $_ -in @('E3extend','E4extend') } {
                $candidate.study -eq 'E4extend' -or $candidate.id -eq 'E3_NSS_T1000'
            }
            default { $candidate.study -eq $Experiment }
        }
        if ($include) { $candidate }
    })
}
if ($RhoPolicyFile) {
    $policies=@(Import-Csv -LiteralPath $RhoPolicyFile)
    foreach ($case in $selected) {
        $policy=@($policies | Where-Object { ($_.case_id -replace 'ADMM[-_]S(?=_|$)','ADMM_J') -eq $case.id })
        if ($policy.Count -gt 1) { throw "Repeated rho policy for $($case.id)." }
        if ($policy.Count) {
            if ($case.study -eq 'E6') { throw 'E6 uses the fixed SS baseline rho=1 for the entire scan.' }
            if ($case.study -eq 'E8') { throw 'E8 uses fixed rho=1 for the entire scan.' }
            $rho=[double]::Parse($policy[0].rho,[cultureinfo]::InvariantCulture)
            if ([double]::IsNaN($rho) -or [double]::IsInfinity($rho) -or $rho -le 0) { throw 'Invalid supplied rho.' }
            $case.rho=$rho; $case.rho_policy=$policy[0].policy
            if ($case.rho_reference -gt 0) { $case.rho_ratio=$rho/$case.rho_reference }
        }
    }
}
if (-not $selected.Count) { throw 'No matching literature case. Use -List to inspect the new case IDs.' }
$selected=@($selected | Sort-Object priority,id)
if ($List) {
    $selected | Select-Object @{Name='id';Expression={$_.id -creplace 'ADMM_J','ADMM_S'}},
        @{Name='group';Expression={$caseGroups[$_.id]}},role,model,
        @{Name='method';Expression={$_.method -creplace '^ADMM_J$','ADMM-S'}},nx,ny,order,steps,
        @{Name='tau';Expression={$_.final_time/$_.steps}},start_time,
        @{Name='end_time';Expression={$_.start_time+$_.final_time}},tolerance,rho,repeat |
        Format-Table -AutoSize
    if ($includeE4) { Invoke-E4 }
    exit 0
}
$build=Join-Path $PSScriptRoot 'build/literature'
$shared=Join-Path $root '_shared'
$plan=Join-Path $shared 'plan.csv'
$existingPlan=if (Test-Path -LiteralPath $plan) { $plan } else { Join-Path $root 'plan.csv' }
if (-not $BuildOnly -and (Test-Path -LiteralPath $existingPlan)) {
    $firstCase=Import-Csv -LiteralPath $existingPlan -Encoding UTF8 | Select-Object -First 1
    $columns=if ($null -eq $firstCase) { @() } else { @($firstCase.psobject.Properties.Name) }
    if ('role' -notin $columns -or 'benchmark' -notin $columns) {
        throw "Results directory '$root' contains a legacy or empty plan.csv. Existing data was preserved. Choose a fresh directory with -Results and use that same directory for plotting."
    }
}
Build-LocalExperiment $PSScriptRoot $build
if ($BuildOnly) {
    if ($includeE4) { Invoke-E4 }
    exit 0
}
$sourceAliases=@{}
$aliasFile=Join-Path $PSScriptRoot 'source_fingerprint_aliases.json'
foreach ($alias in (Get-Content -Raw -LiteralPath $aliasFile | ConvertFrom-Json)) {
    $sourceAliases[$alias.source_sha256]=$alias.compatible_sha256
}
function Get-CompatibleSourceHash([string]$Hash) {
    if ($Hash -and $sourceAliases.ContainsKey($Hash)) { return $sourceAliases[$Hash] }
    return $Hash
}
$sourceHash=Get-CompatibleSourceHash ((Get-Content -Raw -LiteralPath (Join-Path $build 'source.sha256')).Trim())
New-Item -ItemType Directory -Force -Path $shared | Out-Null
Write-Host "Results directory: $root"
$cases | Export-Csv -LiteralPath $plan -NoTypeInformation -Encoding UTF8
function Read-Report([string]$Path) {
    $saved=@{}
    if (Test-Path -LiteralPath $Path) {
        foreach ($line in Get-Content -LiteralPath $Path) {
            if ($line -match '^([^=]+)=(.*)$') { $saved[$Matches[1]]=$Matches[2] }
        }
    }
    if ($saved.ContainsKey('source_sha256')) {
        $saved['source_sha256']=Get-CompatibleSourceHash $saved['source_sha256']
    }
    return $saved
}
function Get-RunPath([string]$Id,[int]$Repeat=1,[switch]$WithoutFields) {
    if (-not $caseGroups.ContainsKey($Id)) { throw "Unknown experiment case '$Id'." }
    $folder="repeat_$Repeat"
    if ($Id -like 'E1_*' -and -not $WithoutFields) { $folder+='_fields' }
    $path=Join-Path $root "$($caseGroups[$Id])/runs/$Id/$folder"
    $flatPath=Join-Path $root "runs/$Id/$folder"
    if ((Test-Path -LiteralPath $flatPath -PathType Container) -and
        -not (Test-Path -LiteralPath $path -PathType Container)) { return $flatPath }
    return $path
}
function Find-SavedParameterMismatch($Case,$Saved,[switch]$LegacyCheck) {
    $ignored=@('repeat','capture','priority','reference','replay')
    if ($LegacyCheck) { $ignored+=@('snapshots','history_step') }
    foreach ($property in $Case.psobject.Properties) {
        if ($property.Name -in $ignored) { continue }
        if (-not $Saved.ContainsKey($property.Name)) {
            if ($LegacyCheck) { return $property.Name }
            continue
        }
        $different=[string]$Saved[$property.Name] -ne [string]$property.Value
        if ($property.Value -is [double] -or $property.Value -is [int]) {
            $actual=[double]::Parse($Saved[$property.Name],[cultureinfo]::InvariantCulture)
            $different=[math]::Abs($actual-[double]$property.Value) -gt 1e-12*[math]::Max(1,[math]::Abs([double]$property.Value))
        }
        if ($different) { return $property.Name }
    }
}
function Test-SavedE1Check($Case,[string]$Folder) {
    $saved=Read-Report (Join-Path $Folder 'results.txt')
    if ($saved['status'] -ne 'complete' -or $saved['source_sha256'] -ne $sourceHash) { return $false }
    if (Find-SavedParameterMismatch $Case $saved -LegacyCheck) { return $false }
    $field=Get-Item -LiteralPath (Join-Path $Folder 'final.bin') -ErrorAction SilentlyContinue
    $historyPath=Join-Path $Folder 'time_history.csv'
    if (-not $field -or $field.Length -ne 8L*$Case.nx*$Case.ny -or
        -not (Test-Path -LiteralPath $historyPath -PathType Leaf)) { return $false }
    $history=@(Import-Csv -LiteralPath $historyPath)
    if ($history.Count -ne $Case.steps -or [int]$history[-1].step -ne $Case.steps) { return $false }
    $residualColumn=if ($history[0].PSObject.Properties['R_h']) {'R_h'}else{'R_J'}
    foreach ($row in $history) {
        $residual=[double]::Parse($row.$residualColumn,[cultureinfo]::InvariantCulture)
        if ($row.accepted -ne '1' -or [double]::IsNaN($residual) -or
            $residual -gt $Case.tolerance*(1+1e-9)) { return $false }
    }
    return $true
}
$failed=[System.Collections.Generic.List[string]]::new()
$precisionChecked=$false
foreach ($case in $selected) {
    $displayId=$case.id -creplace 'ADMM_J','ADMM_S'
    if ($Experiment -eq 'all' -and -not $RunId -and -not $Smoke -and
        -not $precisionChecked -and $case.priority -ge 40) {
        $validationFile=Join-Path $root 'E1/E1_validation.json'
        if (-not (Test-Path -LiteralPath $validationFile)) { $validationFile=Join-Path $root 'E1_validation.json' }
        if (-not(Test-Path -LiteralPath $validationFile)) {
            throw 'E1 phase finished. Run Experiment: plot results and review E1_validation.json before performance experiments. Re-running all reuses completed cases.'
        }
        $validation=Get-Content -Raw -LiteralPath $validationFile | ConvertFrom-Json
        $fingerprints=@($validation.source_fingerprints |
            ForEach-Object { Get-CompatibleSourceHash $_ } | Select-Object -Unique)
        if ($validation.status -ne 'passed' -or $fingerprints.Count -ne 1 -or
            $fingerprints[0] -ne $sourceHash) {
            throw 'E1 accuracy checks are pending, need refinement, or use another executable. Review the error tables and validation report before performance runs.'
        }
        $expected=@($cases | Where-Object {
            $_.study -in @('E1','E1reference','E1check') -and $_.role -ne 'reference_check'
        })
        if (@($validation.configuration).Count -ne $expected.Count) { throw 'E1 validation configuration is stale. Regenerate the plots and report.' }
        foreach ($savedCase in $validation.configuration) {
            $current=@($expected | Where-Object id -eq $savedCase.id)
            if ($current.Count -ne 1) { throw 'E1 validation case IDs differ from the current plan.' }
            foreach ($property in $savedCase.psobject.Properties) {
                $value=$current[0].($property.Name)
                $different=[string]$value -ne [string]$property.Value
                if ($value -is [double] -or $value -is [int]) {
                    $different=[math]::Abs([double]$value-[double]$property.Value) -gt
                        1e-12*[math]::Max(1e-300,[math]::Max([math]::Abs([double]$value),[math]::Abs([double]$property.Value)))
                }
                if ($different) { throw "E1 validation is stale for $($savedCase.id): $($property.Name). Regenerate its results and report." }
            }
        }
        $precisionChecked=$true
    }
    for ($repeat=1; $repeat -le $case.repeat; $repeat++) {
        $out=Get-RunPath $case.id $repeat
        $report=Join-Path $out 'results.txt'
        if ($case.study -eq 'E1check') {
            $previous=Get-RunPath $case.id $repeat -WithoutFields
            if ((Read-Report $report)['status'] -ne 'complete' -and (Test-SavedE1Check $case $previous)) {
                Write-Host "$displayId repeat ${repeat}: previous E1 check reused."
                continue
            }
        }
        New-Item -ItemType Directory -Force -Path $out | Out-Null
        # Keep the file in place: the operating system releases the exclusive handle on exit.
        $lockPath=Join-Path $out '.runner.lock'
        try {
            $runLock=[IO.File]::Open($lockPath,[IO.FileMode]::OpenOrCreate,[IO.FileAccess]::ReadWrite,[IO.FileShare]::None)
        } catch [System.IO.IOException] {
            $failed.Add("$($case.id)/repeat_$repeat : output lock unavailable")
            Write-Warning "Cannot lock '$out'. If another task is running this repeat, wait for it to finish. $($_.Exception.Message)"
            continue
        }
        try {
            $saved=Read-Report $report
            if ($saved.Count) {
                $mismatch=Find-SavedParameterMismatch $case $saved
                if ($mismatch) { throw "Saved parameters differ for $($case.id): $mismatch. Use another -Results directory." }
                if ($saved.ContainsKey('source_sha256') -and $saved.source_sha256 -ne $sourceHash) {
                    throw 'Compiled source fingerprint changed. Use another -Results directory.'
                }
            }
            if ($saved.ContainsKey('status') -and $saved.status -eq 'complete') {
                Write-Host "$displayId repeat ${repeat}: complete, reused."
                continue
            }
            if ($case.role -eq 'mesh_roundoff_probe' -and $saved['status'] -eq 'failed' -and
                $saved['stop_reason'] -eq 'iteration_limit' -and $saved['failed_step'] -eq '1') {
                Write-Host "$displayId repeat ${repeat}: capped probe, reused."
                continue
            }
            $checkpoint=Join-Path $out 'checkpoint.bin'
            $resumeThis=Test-Path -LiteralPath $checkpoint -PathType Leaf
            $hasHistory=Test-Path -LiteralPath (Join-Path $out 'time_history.csv')
            if (-not $resumeThis -and ($hasHistory -or $saved.Count)) {
                $failed.Add("$($case.id)/repeat_$repeat : missing checkpoint")
                Write-Warning "Cannot continue $($case.id): '$out' contains unfinished results but has no checkpoint.bin. Use a new results directory to start this case from the beginning."
                continue
            }
            $missing=$false
            foreach ($dependency in @('reference','replay')) {
                $id=$case.$dependency
                if (-not $id) { continue }
                $path=Get-RunPath $id
                $file=Join-Path $path $(if($dependency -eq 'reference'){'final.bin'}else{'replay.bin'})
                $parent=Read-Report (Join-Path $path 'results.txt')
                $needsComplete=$dependency -eq 'reference' -or $case.mode -eq 'window'
                if (-not(Test-Path -LiteralPath $file) -or ($needsComplete -and (-not $parent.ContainsKey('status') -or $parent.status -ne 'complete'))) {
                    Write-Warning "Missing dependency $id for $($case.id). Run its source trajectory first."
                    $failed.Add("$($case.id): missing $dependency"); $missing=$true
                }
                if (-not $missing -and (-not $parent.ContainsKey('source_sha256') -or $parent.source_sha256 -ne $sourceHash)) {
                    throw "Dependency $id uses another source fingerprint. Use matching results in a fresh -Results directory."
                }
                if (-not $missing -and $dependency -eq 'reference') {
                    foreach ($key in @('nx','ny','lx','ly','epsilon','final_time')) {
                        $actual=[double]::Parse($parent[$key],[cultureinfo]::InvariantCulture)
                        if ([math]::Abs($actual-$case.$key) -gt 1e-12*[math]::Max(1,[math]::Abs($case.$key))) {
                            throw "Reference $id has a different $key for $($case.id)."
                        }
                    }
                }
            }
            if ($missing) { continue }
            $arguments=@()
            foreach ($property in $case.psobject.Properties) {
                if ($property.Name -eq 'priority') { continue }
                $value=$property.Value
                if ($property.Name -eq 'capture' -and $repeat -gt 1) { $value='false' }
                if ([string]::IsNullOrEmpty([string]$value)) { continue }
                if ($property.Name -eq 'replay') { $value=Join-Path (Get-RunPath $value) 'replay.bin' }
                if ($property.Name -eq 'reference') { $value=Get-RunPath $value }
                if ($value -is [double]) { $value=$value.ToString('G17',[cultureinfo]::InvariantCulture) }
                $arguments+=@("--$($property.Name)",[string]$value)
            }
            $arguments+=@('--output',$out,'--resume',$(if($resumeThis){'true'}else{'false'}))
            $action=if($resumeThis){'Resuming from checkpoint:'}else{'Running'}
            Write-Host "$action $displayId, repeat $repeat/$($case.repeat)"
            & (Join-Path $build 'phase_experiment.exe') @arguments
            if ($LASTEXITCODE) {
                $code=$LASTEXITCODE
                $result=if ($case.role -eq 'mesh_roundoff_probe') { Read-Report $report } else { @{} }
                if ($case.role -eq 'mesh_roundoff_probe' -and $code -eq 2 -and
                    $result['status'] -eq 'failed' -and
                    $result['stop_reason'] -eq 'iteration_limit' -and $result['failed_step'] -eq '1') {
                    Write-Host "$displayId reached the diagnostic iteration limit. Trace retained."
                } else {
                    $failed.Add("$($case.id)/repeat_$repeat")
                    Write-Warning "$($case.id)/repeat_$repeat failed with exit code $code. Output: $out"
                }
            }
        } finally {
            $runLock.Dispose()
        }
    }
}
if ($failed.Count) { Write-Warning ('Failed cases: '+($failed -join ', ')); exit 1 }
if ($includeE4) { Invoke-E4 }
if ($Experiment -eq 'E8' -and -not $RunId -and -not $Smoke) {
    Write-Host "Completed E8. Summarize with: python experiment/scripts/summarize_e8.py --results '$root'"
    return
}
Write-Host "Completed selected cases. MATLAB: plot_experiments('$($root.Replace('\','/'))')"

# Selected BDF2 experiments. Importing this file starts no numerical work.
function Merge-Case {
    param([hashtable]$Common, [hashtable]$Overrides)
    $values = @{}
    foreach ($key in $Common.Keys) { $values[$key] = $Common[$key] }
    foreach ($key in $Overrides.Keys) { $values[$key] = $Overrides[$key] }
    return $values
}

function Get-Order2Cases {
    param([ValidateSet(2, 3)][int]$Dimension, [switch]$Smoke)

    $cases = [System.Collections.Generic.List[object]]::new()
    foreach ($model in @('SS', 'NSS')) {
        $rho = if ($model -eq 'SS') { 1.0 } else { 2.0 }
        $common = @{
            model = $model
            beta = 2.0
            rho = $rho
            threads = 16
            source = 'none'
            initial_condition = 'literature_two_mode'
            checkpoint_every = 100
            snapshot_every = 0
            inner_history_step = 0
        }
        if ($Smoke) {
            foreach ($method in @('ADMM', 'ADMM_J', 'PSD')) {
                $cases.Add([pscustomobject](Merge-Case $common @{
                    id = "${model}_smoke_${method}"
                    category = 'smoke'
                    study = 'smoke'
                    method = $method
                    n = if ($Dimension -eq 2) { 8 } else { 6 }
                    length = if ($Dimension -eq 2) { 8.0 } else { 6.0 }
                    epsilon = 0.1
                    tau = 0.02
                    T = 0.04
                    initial_condition = 'smooth_modes'
                    checkpoint_every = 1
                    inner_history_step = 2
                }))
            }
            continue
        }
        $timeSteps = if ($Dimension -eq 2) {
            @(20, 40, 80, 160, 320, 640)
        } else {
            @(20, 40, 80, 160)
        }
        foreach ($steps in $timeSteps) {
            $cases.Add([pscustomobject](Merge-Case $common @{
                id = "${model}_time_${steps}"
                category = 'accuracy'
                study = 'time'
                method = 'ADMM'
                n = if ($Dimension -eq 2) { 128 } else { 32 }
                length = 2.0 * [math]::PI
                epsilon = [math]::Sqrt(0.1)
                tau = 1.0 / $steps
                T = 1.0
                source = 'mms_semidiscrete'
                initial_condition = 'mms'
            }))
        }
        $spaceGrids = if ($Dimension -eq 2) { @(16, 32, 64, 128) } else { @(8, 16, 24, 32) }
        foreach ($n in $spaceGrids) {
            $cases.Add([pscustomobject](Merge-Case $common @{
                id = "${model}_space_${n}"
                category = 'accuracy'
                study = 'space'
                method = 'ADMM'
                n = $n
                length = 2.0 * [math]::PI
                epsilon = [math]::Sqrt(0.1)
                tau = 0.02
                T = 1.0
                source = 'mms_stationary_continuous'
                initial_condition = 'mms'
            }))
        }
        $epsilons = if ($Dimension -eq 2) { @(0.03, 0.05, 0.1) } else { @(0.1, 0.15, 0.2) }
        foreach ($epsilon in $epsilons) {
            $label = $epsilon.ToString('0.00', [cultureinfo]::InvariantCulture).Replace('.', 'p')
            $cases.Add([pscustomobject](Merge-Case $common @{
                id = "${model}_coarsening_${label}"
                category = 'coarsening'
                study = 'coarsening'
                method = 'ADMM_J'
                n = if ($Dimension -eq 2) { 256 } else { 64 }
                length = if ($Dimension -eq 2) { 12.8 } else { 6.4 }
                epsilon = $epsilon
                tau = 0.1
                T = 50.0
                source = 'none'
                initial_condition = 'uniform_random'
                checkpoint_every = 10
                snapshot_every = 10
                inner_history_step = 2
            }))
        }
        $efficiencyGrids = if ($Dimension -eq 2) { @(64, 128, 256) } else { @(16, 24, 32) }
        foreach ($n in $efficiencyGrids) {
            foreach ($tau in @(0.01, 0.1)) {
                $stepLabel = $tau.ToString('0.00', [cultureinfo]::InvariantCulture).Replace('.', 'p')
                foreach ($method in @('ADMM', 'ADMM_J', 'PSD')) {
                    $cases.Add([pscustomobject](Merge-Case $common @{
                        id = "${model}_eff_${n}_${stepLabel}_${method}"
                        category = 'efficiency'
                        study = 'efficiency'
                        method = $method
                        n = $n
                        length = 2.0 * [math]::PI
                        epsilon = if ($Dimension -eq 2) { 0.03 } else { 0.1 }
                        tau = $tau
                        T = 1.0
                        source = 'none'
                        initial_condition = 'literature_two_mode'
                        inner_history_step = 2
                    }))
                }
            }
        }
    }
    return $cases
}

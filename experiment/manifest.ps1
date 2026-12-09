# Literature-based cases. Importing this file never starts a calculation.
function Get-ExperimentResultGroup([string]$Study) {
    switch -Regex ($Study) {
        '^E3replay$|^E4' { return 'E3' }
        '^E[23]'        { return 'E2' }
        '^(E1|E5|E6|E8)'  { return $Matches[1] }
        '^smoke$'       { return 'smoke' }
        default         { throw "No result group for study '$Study'." }
    }
}

function Get-ExperimentCases {
    param([switch]$Smoke)
    $list = [System.Collections.Generic.List[object]]::new()
    function Add-Case {
        param([string]$Id, [string]$Study, [hashtable]$Overrides)
        $case = [ordered]@{
            id=$Id; study=$Study; role='manual'; priority=50
            benchmark='manual'; notes='periodic_CCFD_convex_splitting'
            model='SS'; method='ADMM_J'; initial='literature_mms'; source='none'; mode='evolution'
            nx=512; ny=512; lx=(2*[math]::PI); ly=(2*[math]::PI)
            order=2; steps=100; final_time=1.0; start_time=0; restart='true'
            epsilon=([math]::Sqrt(.1)); mean=0; amplitude=1
            rho=1; rho_reference=0; rho_ratio=1; rho_policy='fixed_numerical_baseline'
            beta=2; mobility=1; sigma=.125; tolerance=1e-8; state_tolerance=1e-8
            seed=2026; radius=18; threads=16; max_iterations=20000; checkpoint_every=100
            history_step=0; repeat=1; rng_grid=512; cold='false'; full_state='false'; capture='false'
            # Match the solver's default for cases without a custom snapshot schedule.
            snapshots='0,1'; replay_times=''; replay=''; reference=''; reference_scheme='none'
        }
        foreach ($key in $Overrides.Keys) { $case[$key]=$Overrides[$key] }
        if ($Study -like 'E1*') {
            $case.capture='true'
            $tau=$case.final_time/$case.steps
            $case.snapshots=(@(0..5 | ForEach-Object {
                $step=[int][math]::Round($_*$case.steps/5)
                ([double]($case.start_time+$step*$tau)).ToString('G17',[cultureinfo]::InvariantCulture)
            })) -join ','
            if ($case.method -eq 'ADMM') {
                $case.history_step=[int][math]::Round($case.steps/2)
            }
        }
        if ($case.model -eq 'NSS' -and -not $Overrides.ContainsKey('rho')) {
            if ($case.beta -le 1) { throw 'The theoretical NSS rho requires beta > 1.' }
            $case.rho_reference=[math]::Sqrt(($case.beta-1)*($case.beta+.125))
            $case.rho=$case.rho_reference*$case.rho_ratio
            $case.rho_policy='theory_sqrt_beta_minus_1_times_beta_plus_1over8'
        }
        $list.Add([pscustomobject]$case)
    }
    if ($Smoke) {
        foreach ($model in @('SS','NSS','PFC')) {
            foreach ($method in @('ADMM','ADMM_J','PSD')) {
                $pfc=$model -eq 'PFC'
                Add-Case "smoke_${model}_$method" 'smoke' @{
                    model=$model; method=$method; role='smoke'; priority=0
                    nx=12; ny=12; steps=2; final_time=.02; threads=2; tolerance=1e-9
                    initial=$(if($pfc){'pfc_li_qiao'}else{'literature_mms'})
                    source=$(if($pfc){'none'}else{'continuous'})
                    epsilon=$(if($pfc){.05}else{[math]::Sqrt(.1)})
                    mean=$(if($pfc){.07}else{0})
                    lx=$(if($pfc){32}else{2*[math]::PI}); ly=$(if($pfc){32}else{2*[math]::PI})
                    history_step=2; benchmark='development_smoke'
                }
            }
        }
        return $list
    }

    # E1a: published continuous manufactured problem with actual BE startup.
    foreach ($model in @('SS','NSS')) {
        $paper=if($model -eq 'SS'){'https://arxiv.org/abs/2302.02361'}else{'https://arxiv.org/abs/2008.03185'}
        foreach ($order in @(1,2)) {
            foreach ($nt in @(40,80,160,320)) {
                Add-Case "E1_MBE_${model}_o${order}_N512_Nt$nt" 'E1' @{
                    model=$model; order=$order; steps=$nt; final_time=1; source='continuous'
                    method='ADMM'; tolerance=1e-9; role='temporal'; priority=20; benchmark=$paper
                    notes='cos_t_sin_x_sin_y__nu_0.1__CCFD_fixed_steps'
                }
            }
            Add-Case "E1_MBE_${model}_o${order}_N1024_Nt320" 'E1check' @{
                model=$model; order=$order; nx=1024; ny=1024; steps=320; source='continuous'
                method='ADMM'; tolerance=1e-9; role='spatial_check'; priority=30; benchmark=$paper
                notes='N1024_spatial_influence_check'
            }
            Add-Case "E1_MBE_${model}_o${order}_N512_Nt320_tight" 'E1check' @{
                model=$model; order=$order; steps=320; source='continuous'; method='ADMM'
                tolerance=1e-10; role='inner_check'; priority=30; benchmark=$paper
            }
            foreach ($method in @('ADMM_J','PSD')) {
                Add-Case "E1_MBE_${model}_o${order}_solver_$method" 'E1check' @{
                    model=$model; order=$order; steps=80; source='continuous'; method=$method
                    tolerance=1e-9; role='solver_check'; priority=30; benchmark=$paper
                }
            }
        }
        Add-Case "E1_MBE_${model}_plot_reference_Nt1280" 'E1time_plot' @{
            model=$model; order=2; steps=1280; source='continuous'; method='PSD'
            tolerance=1e-10; role='plot_reference'; priority=10; benchmark=$paper
            reference_scheme='BDF2_BE_start'; notes='same_grid_PSD_reference_for_four_point_BDF2_plot'
        }
        Add-Case "E1_MBE_${model}_o1_plot_reference_Nt1280" 'E1time_plot' @{
            model=$model; order=1; steps=1280; source='continuous'; method='PSD'
            tolerance=1e-10; role='plot_reference'; priority=11; benchmark=$paper
            reference_scheme='BE_convex_splitting'; notes='same_grid_PSD_reference_for_four_point_BE_plot'
        }
        foreach ($nt in @(5120,10240)) {
            Add-Case "E1_MBE_${model}_time_reference_Nt$nt" 'E1time_reference' @{
                model=$model; order=2; steps=$nt; source='continuous'; method='ADMM'
                tolerance=1e-10; role=$(if($nt -eq 5120){'time_reference'}else{'time_reference_check'})
                priority=$(if($nt -eq 5120){10}else{11}); benchmark=$paper
                reference_scheme='BDF2_BE_start'
                notes='optional_same_grid_continuous_source_reference_for_temporal_error_isolation'
                reference=$(if($nt -eq 10240){"E1_MBE_${model}_time_reference_Nt5120"}else{''})
            }
        }
    }

    # E1b: standard unforced PFC. The reference uses the same spatial operator.
    foreach ($epsilon in @(.05,.5)) {
        $tag=$epsilon.ToString('G',[cultureinfo]::InvariantCulture).Replace('.','p')
        $coarseRef="E1_PFC_eps${tag}_reference_Nt8192"
        foreach ($nt in @(8192,16384)) {
            Add-Case "E1_PFC_eps${tag}_reference_Nt$nt" 'E1reference' @{
                model='PFC'; initial='pfc_li_qiao'; epsilon=$epsilon; mean=.07; lx=32; ly=32
                final_time=2; steps=$nt; method='ADMM'
                # At tau=2/16384, double precision can leave R_h just above 1e-11.
                tolerance=$(if($nt -eq 16384){5e-11}else{1e-11})
                role=$(if($nt -eq 8192){'reference'}else{'reference_check'})
                priority=$(if($nt -eq 8192){10}else{11}); reference_scheme='BDF2_BE_start'
                benchmark='https://doi.org/10.1137/23M1552164'
                notes='same_CCFD_operator_BDF2_reference__published_reference_is_IFRK4'
                reference=$(if($nt -eq 16384){$coarseRef}else{''})
            }
        }
        foreach ($order in @(1,2)) {
            foreach ($nt in @(32,64,128,256,512,1024)) {
                Add-Case "E1_PFC_eps${tag}_o${order}_Nt$nt" $(if($nt -gt 256){'E1extend'}else{'E1'}) @{
                    model='PFC'; initial='pfc_li_qiao'; epsilon=$epsilon; mean=.07; lx=32; ly=32
                    final_time=2; steps=$nt; order=$order; method='ADMM'; tolerance=1e-10
                    role='temporal'; priority=20; reference=$coarseRef; reference_scheme='BDF2_BE_start'
                    benchmark='https://doi.org/10.1137/23M1552164'
                    notes='published_initial_state__CCFD_convex_splitting_instead_of_ETD'
                }
            }
            foreach ($method in @('ADMM_J','PSD')) {
                Add-Case "E1_PFC_eps${tag}_o${order}_solver_$method" 'E1solver_optional' @{
                    model='PFC'; initial='pfc_li_qiao'; epsilon=$epsilon; mean=.07; lx=32; ly=32
                    final_time=2; steps=64; order=$order; method=$method; tolerance=1e-10
                    role='solver_check'; priority=30; reference=$coarseRef; reference_scheme='BDF2_BE_start'
                    benchmark='https://doi.org/10.1137/23M1552164'
                }
            }
        }
    }

    # E2: the published p=4 algebraic problem on the unit periodic square.
    foreach ($n in @(128,256,512)) {
        foreach ($method in @('ADMM','ADMM_J','PSD')) {
            Add-Case "E2_PSD_SS_N${n}_$method" 'E2' @{
                model='SS'; initial='psd_algebra'; mode='algebra'; nx=$n; ny=$n; lx=1; ly=1
                epsilon=.03; final_time=.01; steps=1; order=1; method=$method; cold='true'
                tolerance=1e-10; full_state='true'; history_step=1; capture='true'
                role='algebra'; priority=40; benchmark='https://arxiv.org/abs/1607.01475'
                notes='section_6.1.1_equation_6.4__rhs_from_our_discrete_operator'
            }
        }
    }

    $q=[math]::Sqrt(3)/2
    $physical=@{
        SS=@{model='SS'; initial='literature_random'; epsilon=.03; amplitude=.05; lx=12.8; ly=12.8; mean=0
             benchmark='https://arxiv.org/abs/1607.01475'; notes='published_uniform_random_rule__project_seed_2026__sampled_mean_retained'}
        NSS=@{model='NSS'; initial='literature_random'; epsilon=.02; amplitude=.05; lx=12.8; ly=12.8; mean=0
              benchmark='https://arxiv.org/abs/1903.03296'; notes='adapted_initial_state__PSD_uniform_rule__author_initial_field_unavailable'}
        PFC=@{model='PFC'; initial='single'; epsilon=.325; mean=([math]::Sqrt(.325)/2)
              nx=256; ny=266; lx=(20*[math]::PI/$q); ly=(12*[math]::Sqrt(3)*[math]::PI/$q)
              benchmark='https://arxiv.org/abs/1405.3488'; notes='exact_published_rectangle__global_lattice_coordinates__CCFD_instead_of_FEM'}
    }
    foreach ($model in @('SS','NSS','PFC')) {
        $tau=if($model -eq 'SS'){.01}elseif($model -eq 'NSS'){.004}else{1.0}
        $windowSnapshots=(@(0,20,40,60,80,100) | ForEach-Object {
            ([double]($_*$tau)).ToString('G',[cultureinfo]::InvariantCulture)
        }) -join ','
        foreach ($order in @(1,2)) {
            foreach ($method in @('ADMM','ADMM_J','PSD')) {
                $p=$physical[$model].Clone()
                $p.order=$order; $p.method=$method; $p.steps=100; $p.final_time=100*$tau
                $p.repeat=3; $p.history_step=100; $p.role='window'; $p.priority=50
                $p.snapshots=$windowSnapshots
                Add-Case "E3_${model}_o${order}_$method" 'E3' $p
            }
        }
        foreach ($order in @(1,2)) {
            foreach ($method in @('ADMM','PSD')) {
                $p=$physical[$model].Clone()
                $p.order=$order; $p.method=$method; $p.steps=100; $p.final_time=100*$tau; $p.tolerance=1e-9
                $p.history_step=100; $p.role='cost_accuracy_check'; $p.priority=48
                Add-Case "E3_${model}_o${order}_tight_$method" 'E3check' $p
            }
        }

        if ($model -eq 'NSS') {
            foreach ($method in @('ADMM','ADMM_J')) {
                foreach ($j in -2..2) {
                    $scan=$physical[$model].Clone()
                    $scan.order=2; $scan.method=$method; $scan.steps=100; $scan.final_time=100*$tau
                    $scan.role='rho_scan'; $scan.priority=52; $scan.repeat=3; $scan.history_step=50
                    $scan.rho_ratio=[math]::Pow(2,$j)
                    Add-Case "E2_rho_${model}_${j}_${method}_Nt100" 'E2rho' $scan
                }
            }
        }
    }

    # E6 uses the E2 SS initial state and carries each solver through the entire trajectory.
    $epsilonScan=[ordered]@{'0p01'=.01; '0p03'=.03; '0p05'=.05; '0p1'=.1}
    foreach ($level in $epsilonScan.GetEnumerator()) {
        foreach ($method in @('ADMM','ADMM_J','PSD')) {
            $scan=$physical.SS.Clone()
            $scan.epsilon=$level.Value; $scan.method=$method
            $scan.order=2; $scan.steps=100; $scan.final_time=1.0; $scan.history_step=50
            $scan.rho=1; $scan.rho_policy='fixed_SS_baseline_eps0p03'; $scan.tolerance=1e-8
            $scan.role='epsilon_evolution'; $scan.priority=53
            $scan.notes='E2_SS_random_initial_state__epsilon_sensitivity_over_full_BDF2_trajectory'
            Add-Case "E6_SS_eps$($level.Key)_${method}_Nt100" 'E6' $scan
        }
    }

    # E8: shared BE histories for each ADMM and ADMM-Search BDF2 pair.
    $meshTimeSteps=@{
        SS=[ordered]@{'0p04'=.04; '0p01'=.01; '0p0025'=.0025}
        PFC=[ordered]@{'0p5'=.5; '0p125'=.125; '0p03125'=.03125}
    }
    foreach ($model in @('SS','PFC')) {
        $pfc=$model -eq 'PFC'
        $minTau=($meshTimeSteps[$model].Values | Measure-Object -Minimum).Minimum
        foreach ($level in $meshTimeSteps[$model].GetEnumerator()) {
            $tau=$level.Value
            foreach ($n in @(32,64,128,256,512)) {
                $prefix='E8_{0}_N{1:0000}_tau{2}' -f $model,$n,$level.Key
                $tauText=$tau.ToString('G17',[cultureinfo]::InvariantCulture)
                $startup=@{
                    model=$model; method='ADMM'; source='none'; order=2; steps=1; final_time=$tau
                    nx=$n; ny=$n; epsilon=$(if($pfc){.35}else{.03})
                    initial=$(if($pfc){'pfc_smooth'}else{'two_mode'})
                    mean=$(if($pfc){-.35}else{0})
                    amplitude=.1; rho=1; cold='true'; threads=4; max_iterations=160
                    history_step=1; replay_times=$tauText; snapshots="0,$tauText"
                    tolerance=1e-10; priority=54; role='mesh_be_startup'
                    benchmark='mesh_uniform_residual'; notes='Shared_BE_history_for_E8_BDF2_solvers'
                }
                Add-Case "${prefix}_BE" 'E8' $startup
                foreach ($method in @('ADMM','ADMM_J')) {
                    $scan=$startup.Clone()
                    $scan.method=$method; $scan.mode='window'; $scan.start_time=$tau
                    $scan.restart='false'; $scan.replay="${prefix}_BE"; $scan.history_step=2
                    $scan.replay_times=''; $scan.snapshots='0,1'
                    $scan.tolerance=1e-8; $scan.priority=55; $scan.role='mesh_bdf2'
                    $scan.notes='Cold_restart_from_shared_BE_history__BDF2_step_2'
                    Add-Case "${prefix}_${method}" 'E8' $scan
                    if ($n -in @(64,512) -and $tau -eq $minTau) {
                        $probe=$scan.Clone()
                        $probe.priority=56; $probe.role='mesh_roundoff_probe'
                        $probe.tolerance=1e-15; $probe.max_iterations=110
                        $probe.notes='Same_frozen_BDF2_step__strict_tolerance_diagnostic'
                        Add-Case "${prefix}_${method}_probe" 'E8' $probe
                    }
                }
            }
        }
    }

    $p=$physical.SS.Clone()
    $p.steps=1000; $p.final_time=10; $p.role='early'; $p.priority=70
    $p.snapshots='0,10'; $p.replay_times='10'
    Add-Case 'E4_SS_early_T10' 'E4early' $p
    foreach ($model in @('SS','NSS')) {
        $p=$physical[$model].Clone()
        $p.order=2; $p.steps=100000; $p.final_time=1000; $p.role='long'; $p.priority=71
        $p.snapshots='0,10,50,100,400,1000'; $p.replay_times='100'
        Add-Case "E3_${model}_T1000" 'E4' $p
    }
    $p=$physical.NSS.Clone()
    $p.steps=125000; $p.final_time=5000; $p.start_time=1000; $p.mode='window'; $p.restart='true'
    $p.replay='E3_NSS_T1000'; $p.history_step=100001; $p.role='segment'; $p.priority=73
    $p.snapshots='1000,3000,6000'; $p.replay_times='6000'
    Add-Case 'E4_NSS_stage2_T6000' 'E4extend' $p
    $p=$physical.NSS.Clone()
    $p.steps=1837500; $p.final_time=294000; $p.start_time=6000; $p.mode='window'; $p.restart='true'
    $p.replay='E4_NSS_stage2_T6000'; $p.history_step=125001; $p.role='segment'; $p.priority=74
    $p.snapshots='6000,10000,30000,60000,100000,200000,300000'
    Add-Case 'E4_NSS_stage3_T300000' 'E4extend' $p
    foreach ($nt in @(150,300)) {
        $p=$physical.PFC.Clone()
        $p.steps=$nt; $p.final_time=150; $p.snapshots='0,25,150'; $p.replay_times='25'
        $p.role=$(if($nt -eq 150){'crystal'}else{'time_check'})
        $p.priority=$(if($nt -eq 150){60}else{61})
        Add-Case "E5_PFC_single_Nt$nt" 'E5' $p
    }

    # Frozen genuine time layers are replayed after source trajectories exist.
    foreach ($model in @('SS','NSS','PFC')) {
        $trajectory=if($model -eq 'PFC'){'E5_PFC_single_Nt150'}else{"E3_${model}_T1000"}
        $original=@($list | Where-Object id -eq $trajectory)[0]
        foreach ($method in @('ADMM','ADMM_J','PSD')) {
            $p=@{}
            foreach ($property in $original.psobject.Properties) {
                if($property.Name -notin @('id','study')) { $p[$property.Name]=$property.Value }
            }
            $p.mode='replay'; $p.method=$method; $p.cold='true'; $p.repeat=3; $p.priority=80
            $p.role='replay'; $p.replay=$trajectory; $p.snapshots='0,1'; $p.replay_times=''
            $replayTime=[double](($original.replay_times -split ',')[0])
            $p.history_step=[int][math]::Round(($replayTime-$original.start_time)/($original.final_time/$original.steps))
            Add-Case "E3_frozen_${model}_$method" 'E3replay' $p
        }
    }
    return $list
}

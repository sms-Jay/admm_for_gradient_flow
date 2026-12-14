"""Run the three independent NSS mesh studies or re-read their frozen results."""

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

from run_solver_studies import (EXPERIMENT, compatible_replay, fingerprint, number,
                                read_csv, report, run, write_csv)

CONFIG = json.loads((EXPERIMENT / 'configs/nss_mesh.json').read_text(encoding='utf-8'))
E8, E9, E9B = CONFIG['studies']
ROOT = EXPERIMENT / 'results/NSS_mesh'
EXE = EXPERIMENT / 'build/nss_mesh/phase_experiment.exe'


def inputs(study, n, tau):
    spec = CONFIG['studies'][study]
    beta = spec['beta']
    penalty = spec['rho']
    if penalty == 'recommended':
        if beta <= 1:
            raise ValueError('The positive lower Hessian bound requires beta > 1.')
        penalty = math.sqrt((beta-1)*(beta+1/8))
    return dict(CONFIG['common'], study=study, nx=n, ny=n, lx=math.tau, ly=math.tau,
                final_time=tau, beta=beta, rho=penalty, benchmark='mesh_uniform_residual')


def cases(root):
    # E8 and E9 deliberately use one and the same replay file. The beta=1
    # split changes both the startup and BDF2 problems, so gets its own BE.
    for study, spec in CONFIG['studies'].items():
        owner = E8 if study == E9 else study
        for tau in (CONFIG['time_steps'] if study == E8 else [CONFIG['absolute_dt']]):
            for n in CONFIG['grids']:
                common = inputs(study, n, tau)
                tag = f"N{n:04d}_tau{str(tau).replace('.', 'p')}"
                start = dict(common, study=owner, id=owner+'_'+tag+'_BE', role='mesh_be_startup',
                             method='ADMM', mode='evolution', history_step=1, replay_times=str(tau),
                             snapshots=f'0,{tau}', tolerance=CONFIG['be_tolerance'])
                folder = root / owner / 'histories' / start['id'] / 'repeat_1'
                if study != E9:
                    yield start, folder
                for solver in spec['methods']:
                    case = dict(common, id=study+'_'+tag+'_'+solver, method=solver,
                                role='mesh_bdf2' if study == E8 else 'absolute_residual_bdf2',
                                mode='window', restart=False, start_time=tau, history_step=2,
                                replay=str(folder / 'replay.bin'), snapshots='0,1',
                                sweep_diagnostics=(study == E8))
                    if study != E8:
                        case['absolute_tolerance'] = CONFIG['absolute_tolerance']
                    yield case, root / study / 'runs' / case['id'] / 'repeat_1'


def check_start(folder, case):
    file = folder / 'replay.bin'
    t = read_csv(folder / 'time_history.csv')
    if (report(folder / 'results.txt').get('status') != 'complete' or len(t) != 1 or
            float(t[0]['R_h']) > CONFIG['be_tolerance'] or t[0]['accepted'] != '1' or
            not compatible_replay(file, case, 2, 2*case['final_time'])):
        raise RuntimeError(f'Unusable shared BE history: {file}')


def execute(root, executable):
    if not executable.is_file():
        raise FileNotFoundError(executable)
    failures = []
    for case, folder in cases(root):
        if case['mode'] == 'window':
            check_start(Path(case['replay']).parent, case)
        status = run(case, folder, executable)
        if status not in ('failed', 'complete'):
            raise RuntimeError(f'{status}: {folder}')
        if case['mode'] == 'evolution':
            check_start(folder, case)
        elif status == 'failed':
            failures.append(case['id'])
    return failures


def read_solve(case, folder):
    raw = read_csv(folder / 'iteration_history.csv')
    absolute = case['study'] != E8
    grid = read_csv(folder / 'absolute_history.csv') if absolute else []
    stamp = json.loads((folder / 'command.json').read_text())
    time, = read_csv(folder / 'time_history.csv')
    args = stamp['arguments']
    saved = dict(zip(args[::2], args[1::2]))
    for k, value in case.items():
        if k != 'replay' and saved['--'+k] != number(value):
            raise ValueError(f"Changed {k} for {folder}")
    if stamp['replay_sha256'] != fingerprint(Path(case['replay'])):
        raise ValueError(f'BE history changed for {folder}')
    if len(raw) != int(time['iterations'])+1 or (absolute and len(raw) != len(grid)):
        raise ValueError(f'Incomplete history for {folder}')
    ok = time['accepted'] == '1'
    method = case['method']
    meta = dict(N=case['nx'], h=case['lx']/case['nx'], dt=case['final_time'],
                epsilon_m=case['epsilon'], beta=case['beta'], sigma=case['sigma'],
                rho=case['rho'], solver='ADMM-Search' if method == 'ADMM_J' else method)
    scale = max(1., float(grid[0]['maintained_residual'] if absolute else raw[0]['residual_l2']))
    rows, hits = [], []
    for k, r in enumerate(raw):
        v = grid[k] if absolute else {}
        if int(r['k']) != k or int(v.get('k', k)) != k:
            raise ValueError(f'Nonconsecutive sweep in {folder}')
        nr = float(r['R_h'])
        maintained = float(v['maintained_residual'] if absolute else r['residual_l2'])
        recomputed = float(v['grid_residual']) if absolute else None
        if not math.isclose(nr, maintained/scale, rel_tol=2e-13):
            raise ValueError(f'Normalization mismatch at {folder}, k={k}')
        if (recomputed <= case['absolute_tolerance'] if absolute else nr <= case['tolerance']):
            hits.append(k)
        nf, ni = int(r['forward_fft']), int(r['inverse_fft'])
        vf, vi = int(v.get('verification_forward_fft', 0)), int(v.get('verification_inverse_fft', 0))
        if absolute and ((vf, vi) != (k+1, k+1) or
                         (nf, ni) != (int(v['solver_forward_fft']), int(v['solver_inverse_fft']))):
            raise ValueError(f'FFT accounting mismatch at {folder}, k={k}')
        alpha = float(r['alpha'])
        if method != 'PSD' and ((k == 1 and alpha != 1.) or
                                not .1 <= alpha <= 1.9 or (method == 'ADMM' and alpha != 1.)):
            raise ValueError(f'Invalid ADMM step at {folder}, k={k}')
        status = ('converged' if ok else 'failed') if k == len(raw)-1 else 'running'
        rows.append(dict(meta, iteration=k, absolute_residual=recomputed if absolute else maintained,
                         normalized_residual=nr, FFT_count=nf+ni, wall_time=float(r['seconds']),
                         alpha=alpha if k else '', convergence_status=status,
                         maintained_residual=maintained, grid_residual=recomputed,
                         normalization_scale=scale, solver_forward_fft=nf, solver_inverse_fft=ni,
                         verification_forward_fft=vf, verification_inverse_fft=vi,
                         verification_FFT_count=vf+vi, verification_seconds=v.get('verification_seconds',0)))
    last = rows[-1]
    if ok and hits != [last['iteration']]:
        raise ValueError(f'Terminal state was not the first hit in {folder}')
    summary = dict(meta, case_id=case['id'], convergence_status=last['convergence_status'],
                   stop_reason=time['stop_reason'], first_below_tolerance=hits[0] if hits else '',
                   sweeps=last['iteration'] if ok else '', final_k=last['iteration'],
                   stopping_test='absolute_grid' if absolute else 'normalized_internal',
                   tolerance=case.get('absolute_tolerance',case['tolerance']),
                   initial_residual=rows[0]['absolute_residual'], normalization_scale=scale,
                   replay_sha256=stamp['replay_sha256'], source_sha256=stamp['source_sha256'],
                   solve_seconds=time['solve_seconds'])
    for name in ('absolute_residual','normalized_residual','maintained_residual','grid_residual',
                 'FFT_count','wall_time','solver_forward_fft','solver_inverse_fft',
                 'verification_forward_fft','verification_inverse_fft','verification_FFT_count',
                 'verification_seconds'):
        summary[name] = last[name]
    return rows, summary, raw


def dr_trace(raw, history, summary):
    # At raw[k+1] the unit step ending in z^(k+1) has produced D_k.
    n, tau, sigma, rho = (summary[k] for k in ('N','dt','sigma','rho'))
    eps = summary['epsilon_m']
    lip = 1+1/8
    def factor(kappa):
        chi = rho*kappa + lip/rho
        return chi/(1+chi)
    bar = 1/math.sqrt(6*sigma)
    sharp = math.sqrt(tau/(6*(eps**2+sigma*tau)))
    exact = float(raw[0]['kappa_exact'])
    # Independently check the maximum over the discrete CCFD symbol.
    axis = [4*(math.sin(math.pi*i/n)/summary['h'])**2 for i in range(n//2+1)]
    spectral = max((x+y)/(1.5/tau+(eps**2+sigma*tau)*(x+y)**2) for x in axis for y in axis)
    if not math.isclose(exact, spectral, rel_tol=3e-15) or not exact <= sharp <= bar:
        raise ValueError(f'CCFD symbol mismatch at N={n}')
    meta = dict(N=n,dt=tau,beta=summary['beta'],rho=rho,epsilon_m=eps,sigma=sigma,
                L_F=lip,kappa_bar=bar,kappa_sharp=sharp,kappa_exact=exact,
                q_theory=factor(bar),q_sharp=factor(sharp),q_spectral=factor(exact))
    trace = []
    for k, row in enumerate(raw[2:], 1):
        d, prox, err, z0, z1 = (float(row[key]) for key in
                               ('D_previous','D_previous_prox','identity_error','z_before','z_after'))
        threshold = 100*sys.float_info.epsilon*max(1., z0, z1)
        trace.append(dict(meta, iteration=k, D_k=d, D_k_prox=prox, state_identity_error=err,
                          norm_difference=abs(d-prox), z_norm=z0, z_next_norm=z1,
                          absolute_residual=history[k]['absolute_residual'],
                          normalized_residual=history[k]['normalized_residual'],
                          roundoff_threshold=threshold, D_roundoff_flag=int(d <= threshold)))
    valid = []
    for i, row in enumerate(trace):
        following = trace[i+1] if i+1<len(trace) else None
        row['roundoff_flag'] = int(row['D_roundoff_flag'] or
                                   (following is not None and following['D_roundoff_flag']))
        q = following['D_k']/row['D_k'] if following and row['D_k'] else math.nan
        row['q_step'] = q
        row['D_next'] = following['D_k'] if following else math.nan
        row['valid_ratio'] = int(not row['roundoff_flag'] and math.isfinite(q))
        if row['valid_ratio']:
            valid.append(q)
        for bound in ('q_spectral','q_sharp','q_theory'):
            row['exceeds_'+bound] = int(row['valid_ratio'] and q>meta[bound])
        if row['exceeds_q_spectral']:
            print('Check DR bound:', row, following)
    tail = valid[-5:]
    stats = dict(meta, valid_pairs=len(valid), flagged_increments=sum(t['D_roundoff_flag'] for t in trace),
                 max_q_step=max(valid, default=math.nan),
                 mean_q_step=statistics.fmean(valid) if valid else math.nan,
                 last_q_step=valid[-1] if valid else math.nan,
                 last_five_mean=statistics.fmean(tail) if tail else math.nan,
                 max_identity_error=max((t['state_identity_error'] for t in trace),default=math.nan),
                 max_norm_difference=max((t['norm_difference'] for t in trace),default=math.nan),
                 min_D=min((t['D_k'] for t in trace),default=math.nan),
                 final_absolute_residual=summary['absolute_residual'], sweeps=summary['sweeps'])
    for bound in ('q_spectral','q_sharp','q_theory'):
        stats['exceeds_'+bound] = sum(t['exceeds_'+bound] for t in trace)
    return trace, stats


def summarize(root):
    histories, summaries = ({key: [] for key in CONFIG['studies']} for _ in range(2))
    dr, factors, starts, failures = [], [], {}, []
    for case, folder in cases(root):
        key = (case['beta'],case['nx'],case['final_time'])
        if case['mode'] == 'evolution':
            check_start(folder,case)
            tt, = read_csv(folder/'time_history.csv')
            starts[key] = dict(beta=key[0],N=key[1],dt=key[2],rho=case['rho'],
                               sweeps=tt['iterations'],normalized_residual=tt['R_h'],
                               replay_sha256=fingerprint(folder/'replay.bin'),
                               replay=(folder/'replay.bin').relative_to(root).as_posix())
            continue
        rows, summary, raw = read_solve(case, folder)
        if starts[key]['replay_sha256'] != summary['replay_sha256']:
            raise ValueError(f'Unexpected BE history at {folder}')
        study = case['study']
        histories[study].extend(rows)
        summaries[study].append(summary)
        if summary['convergence_status'] != 'converged':
            failures.append(case['id'])
        if study == E9B and case['method'] == 'ADMM':
            trace, stats = dr_trace(raw, rows, summary)
            dr.extend(trace)
            factors.append(stats)
    write_csv(root/'be_histories.csv', list(starts.values()))
    for study, totals in summaries.items():
        write_csv(root/study/'history.csv', histories[study])
        write_csv(root/study/'summary.csv', totals)
        print(study, len(totals), 'BDF2 solves:', [r['sweeps'] for r in totals])
    write_csv(root/E9B/'dr_history.csv', dr)
    write_csv(root/E9B/'dr_summary.csv', factors)
    for f in factors:
        print(f"N={f['N']} valid={f['valid_pairs']} max={f['max_q_step']:.10f}"
              f" spectral={f['q_spectral']:.10f} violations={f['exceeds_q_spectral']}")
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results', type=Path, default=ROOT)
    ap.add_argument('--executable', type=Path, default=EXE)
    ap.add_argument('--phase', choices=['all', 'run', 'summarize'], default='all')
    args = ap.parse_args()
    root = args.results.resolve()
    failures = []
    if args.phase != 'summarize':
        failures = execute(root, args.executable.resolve())
    if args.phase != 'run':
        failures = summarize(root)
    if failures:
        print('Failed cases retained:', *failures)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())

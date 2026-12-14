"""Run independent E9c trajectories and validate their grid-based first hits."""

import argparse
import concurrent.futures
import itertools
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path

from run_solver_studies import EXPERIMENT, cxx_arguments, fingerprint, read_csv, write_csv

CONFIG = json.loads((EXPERIMENT / 'configs/e9c.json').read_text(encoding='utf-8'))
ROOT = EXPERIMENT / 'results/E9c'
EXE = EXPERIMENT / 'build/e9c'/('e9c.exe' if sys.platform == 'win32' else 'e9c')


def cases():
    for n in sorted(CONFIG['grids'], reverse=True):
        for solver in CONFIG['methods']:
            for policy in CONFIG['strategies']:
                name = f'E9c_N{n:04d}_{solver}_{policy}'
                yield dict(CONFIG['common'], id=name, method=solver, restart_strategy=policy,
                           lx=math.tau, ly=math.tau, nx=n, ny=n)


def launch(case, root, exe):
    dest = root/'runs'/case['id']
    print('Running', case['id'], flush=True)
    args = cxx_arguments(case, dest)
    proc = subprocess.run([str(exe), *args], check=False)
    if dest.is_dir():
        (dest/'command.json').write_text(json.dumps(
            dict(case=case, executable_sha256=fingerprint(exe), exit_code=proc.returncode),
            indent=2), encoding='utf-8')
    print('Finished', case['id'], 'exit', proc.returncode, flush=True)
    return proc.returncode


def execute(root, exe, jobs):
    if not exe.is_file():
        raise FileNotFoundError(exe)
    (root/'runs').mkdir(exist_ok=False, parents=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        tasks = [pool.submit(launch, case, root, exe) for case in cases()]
        return [task.result() for task in tasks]


def groups(file):
    return [list(g) for _, g in itertools.groupby(read_csv(file), key=lambda r: int(r['step']))]


def validate(case, folder):
    """Check first hits against the independent grid history, never against R_h."""
    steps = read_csv(folder / 'steps.csv')
    grids = groups(folder / 'absolute_history.csv')
    inner = groups(folder / 'iteration_history.csv')
    if not steps or len(steps) != len(grids) or len(steps) != len(inner):
        raise ValueError(f'{folder}: incomplete time-step history')
    accepted = []
    previous_lambda = 0
    cumulative = 0
    solver = 'ADMM' if case['method'] == 'ADMM' else 'ADMM-Search'
    meta = dict(model='NSS', solver=solver, restart_strategy=case['restart_strategy'], N=case['nx'])
    for j, (row, check, sweeps) in enumerate(zip(steps, grids, inner), 1):
        context = f"{case['id']} step {j}"
        k = int(row['inner_iterations'])
        cumulative += k
        ok = row['convergence_status'] == 'converged'
        if (int(row['time_step']) != j or not math.isclose(float(row['physical_time']),
                j * case['final_time'] / case['steps']) or
                any(row[key] != str(value) for key, value in meta.items()) or
                int(row['cumulative_iterations']) != cumulative or
                int(row['zero_sweep']) != (ok and k == 0) or k > case['max_iterations'] or
                len(check) != k + 1 or len(sweeps) != k + 1):
            raise ValueError(f'{context}: unexpected step or iteration count')
        expected = previous_lambda if meta['restart_strategy'] == 'Reuse' else 0
        previous_lambda = float(row['final_multiplier_norm'])
        # The field is retained in place, but reduction order in its parallel
        # norm can differ by a few ulps. Zero reset still requires exactly zero.
        if (not math.isclose(float(row['initial_multiplier_norm']), expected, rel_tol=2e-15) or
                (k == 0 and not math.isclose(previous_lambda, expected, rel_tol=2e-15))):
            raise ValueError(f'{context}: unexpected multiplier at restart or zero sweeps')
        for i, (test, sweep) in enumerate(zip(check, sweeps)):
            residual = float(test['grid_residual'])
            hit = residual <= case['absolute_tolerance']
            alpha = float(sweep['alpha'])
            if (int(test['step']) != j or int(sweep['step']) != j or int(test['k']) != i or
                    int(sweep['k']) != i or float(test['absolute_tolerance']) != case['absolute_tolerance'] or
                    int(test['threshold_reached']) != hit or int(test['accepted']) != (ok and i == k) or
                    (ok and (not math.isfinite(residual) or hit != (i == k))) or
                    int(test['verification_forward_fft']) != i+1 or
                    int(test['verification_inverse_fft']) != i+1 or
                    not 0.1 <= alpha <= 1.9 or ((i <= 1 or solver == 'ADMM') and alpha != 1)):
                raise ValueError(f'{context} sweep {i}: invalid stopping test, FFT count or relaxation')
        nf = int(check[-1]['solver_forward_fft']) + int(check[-1]['solver_inverse_fft'])
        if (row['final_absolute_residual'] != check[-1]['grid_residual'] or
                int(row['solver_fft']) != nf or int(row['verification_fft']) != 2*(k+1) or
                int(row['FFT_count']) != nf + 2*(k+1)):
            raise ValueError(f'{context}: final residual or FFT totals mismatch')
        row['initial_absolute_residual'] = check[0]['grid_residual']
        if ok:
            accepted.append(k)
        elif j != len(steps):
            raise ValueError(f'{context}: trajectory continued after a rejected step')
    if len(steps) > case['steps'] or (len(steps) != case['steps'] and len(steps) == len(accepted)):
        raise ValueError(f'{folder}: incomplete or extra steps')
    converged = len(accepted) == case['steps']
    summary = dict(meta, max_iterations=max(accepted, default=''),
                   mean_iterations=statistics.fmean(accepted) if accepted else '',
                   median_iterations=statistics.median(accepted) if accepted else '',
                   total_iterations=sum(accepted), max_accepted_residual=max(
                       (float(r['final_absolute_residual']) for r in steps[:len(accepted)]), default=''),
                   zero_sweep_count=accepted.count(0), successful_steps=len(accepted),
                   convergence_status='converged' if converged else 'failed',
                   failed_step='' if converged else len(steps),
                   failure_reason='' if converged else steps[-1]['stop_reason'])
    return steps, summary


def summarize(root):
    rows, totals = [], []
    for case in sorted(cases(), key=lambda c: c['nx']):
        folder = root / 'runs' / case['id']
        stamp = json.loads((folder / 'command.json').read_text(encoding='utf-8'))
        if stamp['case'] != case:
            raise ValueError(f'{folder}: saved case differs from the requested configuration')
        steps, summary = validate(case, folder)
        rows.extend(steps)
        totals.append(summary)
        print(case['id'], summary['convergence_status'], 'steps', summary['successful_steps'],
              'max', summary['max_iterations'], 'mean', summary['mean_iterations'])
    # Put the prescribed columns first, followed by verification metadata.
    first = ('model', 'solver', 'restart_strategy', 'N', 'time_step', 'physical_time',
             'initial_absolute_residual', 'final_absolute_residual', 'inner_iterations',
             'cumulative_iterations', 'FFT_count', 'zero_sweep', 'convergence_status')
    rows = [{**{field: row[field] for field in first}, **row} for row in rows]
    write_csv(root / 'E9c_steps.csv', rows)
    write_csv(root / 'E9c_summary.csv', totals)
    return any(row['convergence_status'] != 'converged' for row in totals)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase', choices=['all', 'run', 'summarize'], default='all')
    parser.add_argument('--executable', type=Path, default=EXE)
    parser.add_argument('--results', type=Path, default=ROOT)
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    status = []
    if args.phase != 'summarize':
        status = execute(args.results, args.executable.resolve(), args.jobs)
    failed = args.phase != 'run' and summarize(args.results)
    return 2 if failed or any(status) else 0


if __name__ == '__main__':
    sys.exit(main())

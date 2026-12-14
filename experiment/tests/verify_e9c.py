"""Check E9c independently from the saved sweep logs. No compiled solver required."""

import argparse
import itertools
import math
from pathlib import Path

import numpy as np

from verify_nss_mesh import GRIDS, close, residual, rows, symbol


TAU = .004


def initial(n):
    x = (np.arange(n)+.5)*math.tau/n
    return .1*(np.outer(np.sin(3*x), np.sin(2*x)) + np.outer(np.sin(5*x), np.sin(5*x)))


def check_updates(folder, steps, reuse):
    """Check BE and the first two BDF2 updates with recorded alphas and NumPy."""
    n = 32
    h = math.tau/n
    nu = symbol(n)

    def slope(u):
        return np.array([s for j in (0, 1) for s in
                         (np.roll(u, -1, j)-u, u-np.roll(u, 1, j))]) / (math.sqrt(2)*h)

    def adjoint(g):
        return sum(np.roll(g[2*j], 1, j)-g[2*j]+g[2*j+1]-np.roll(g[2*j+1], -1, j)
                   for j in (0, 1)) / (math.sqrt(2)*h)

    current, older = initial(n), None
    multiplier = np.zeros((4, n, n))
    alphas = rows(folder/'iteration_history.csv')
    records = rows(folder/'absolute_history.csv')
    index = 0
    for step in steps[:3]:
        if not reuse:
            multiplier.fill(0)
        close(step['initial_multiplier_norm'], h*np.linalg.norm(multiplier), atol=1e-11)
        be = older is None
        eta = 0 if be else TAU/8
        q = (1 if be else 1.5)/TAU + (.02**2 + eta)*nu**2
        history = current if be else 2*current-older/2
        explicit = current if be else 2*current-older
        rhs = (np.fft.fft2(history)/TAU + nu*np.fft.fft2(explicit)
               + eta*nu**2*np.fft.fft2(current))
        u = current.copy()
        for k in range(int(step['inner_iterations'])+1):
            if k:
                a = slope(u)+multiplier
                radius = np.linalg.norm(a, axis=0)
                s = radius.copy()
                for _ in range(10):
                    factor = 2 - 1/(1+s*s)
                    s -= (factor*s-radius)/(factor+2*s*s/(1+s*s)**2)
                v = a/(2-1/(1+s*s))
                trial = np.fft.ifft2((rhs+np.fft.fft2(adjoint(v-multiplier)))/(q+nu)).real
                alpha = float(alphas[index]['alpha'])
                u += alpha*(trial-u)
                multiplier += alpha*(slope(trial)-v)
            norm, _ = residual(u, current, older, TAU, 1)
            close(records[index]['grid_residual'], norm, atol=1e-10)
            assert (norm <= 1e-6) == (k == int(step['inner_iterations']))
            index += 1
        close(step['final_multiplier_norm'], h*np.linalg.norm(multiplier), atol=1e-11)
        older, current = current, u


def verify(root):
    summary = rows(root/'E9c_summary.csv')
    steps = rows(root/'E9c_steps.csv')
    assert len(summary) == 20 and len(steps) == 2000
    key = lambda r: (int(r['N']), r['solver'], r['restart_strategy'])
    combinations = set(itertools.product(GRIDS, ('ADMM', 'ADMM-Search'), ('Reset', 'Reuse')))
    for config in summary:
        n, method, strategy = key(config)
        combinations.remove(key(config))
        raw_method = 'ADMM' if method == 'ADMM' else 'ADMM_J'
        folder = root/'runs'/f'E9c_N{n:04d}_{raw_method}_{strategy}'
        run = [s for s in steps if key(s) == key(config)]
        assert len(run) == int(config['successful_steps']) == 100
        assert config['convergence_status'] == 'converged'
        u0 = initial(n)
        norm, err = residual(u0, u0, None, TAU, 1)
        close(run[0]['initial_absolute_residual'], norm, atol=err)
        if n == 32:
            check_updates(folder, run, strategy == 'Reuse')
        counts = np.array([int(s['inner_iterations']) for s in run])
        for i, s in enumerate(run):
            assert s['convergence_status'] == 'converged' and int(s['time_step']) == i+1
            assert 0 <= float(s['final_absolute_residual']) <= 1e-6
            assert int(s['cumulative_iterations']) == counts[:i+1].sum()
            assert int(s['FFT_count']) == 9 + 6*counts[i]
        assert int(config['zero_sweep_count']) == np.sum(counts == 0)
        assert int(config['total_iterations']) == counts.sum()
        assert int(config['max_iterations']) == counts.max()
        close(config['mean_iterations'], counts.mean())
        close(config['median_iterations'], np.median(counts))
        close(config['max_accepted_residual'], max(float(s['final_absolute_residual']) for s in run))
    assert not combinations
    print('Passed: 2,000 accepted steps, all summary statistics and initial residuals, '
          'N=32 independent BE and BDF2 checks with both strategies and methods.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path(__file__).resolve().parents[1]/'results/E9c')
    verify(parser.parse_args().results)

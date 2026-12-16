"""Offline algebraic identities and seeded numerical diagnostics for PC-000905."""
import json
import os
from collections import Counter
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.special import entr, sici

import sympy as sp

SEED = 20261217
DRAWS = 4096
rng = np.random.default_rng(SEED)


def exact_checks():
    radial, phase, other = sp.symbols('r z w')
    mixing = sp.Matrix([[3, 4], [4, -3]]) / 5
    operator = sp.diag(phase, other) * mixing
    determinant = (sp.eye(2) - radial * operator).det()
    minor = determinant.subs(phase, 0)
    assert sp.cancel((sp.eye(2) - radial * operator).inv()[0, 0] - minor / determinant) == 0
    for power in range(1, 11):
        trace = sp.expand((operator**power).trace())
        coeffs = sp.Poly(trace, phase, other).terms()
        assert all(sum(index) == power for index, value in coeffs)
        norm = sum(value**2 for index, value in coeffs)
        weighted = sum(sum(index) * value**2 for index, value in coeffs)
        assert sp.expand(weighted - power * norm) == 0
    parameter = sp.Symbol('t', positive=True)
    for size in range(1, 33):
        ratio = sum(parameter**index for index in range(size))
        assert sp.expand((1 - parameter) * ratio - (1 - parameter**size)) == 0
        assert ratio.subs(parameter, 1) == size
        assert sp.cancel(sp.diff(sp.log(ratio), parameter) - 1 / (1 - parameter)
                         + size * parameter**(size - 1) / (1 - parameter**size)) == 0
        assert sp.discriminant(phase**size - 1, phase)**2 == size**(2 * size)


def coupled(size):
    delay = size - 1
    coupling, split = sp.Rational(3, 5), sp.Rational(4, 5)
    level, phase, product, circle = sp.symbols('level phase product circle', nonzero=True)
    scatter = sp.zeros(size)
    scatter[0, 0], scatter[0, 1] = coupling, split
    scatter[-1, 0], scatter[-1, 1] = split, -coupling
    for index in range(1, delay):
        scatter[index, index + 1] = 1
    assert scatter.T * scatter == sp.eye(size)
    operator = sp.diag(phase, *([1] * (delay - 1)), product) * scatter
    char = (level * sp.eye(size) - operator).det()
    branch = level * (level**delay + coupling * product) / (coupling * level**delay + product)
    assert sp.cancel(char.subs(phase, branch)) == 0
    denominator = (1 - coupling * circle) * (1 - coupling / circle)
    poisson = split**2 / denominator
    speed = 1 + delay * poisson
    change = {product: -circle * level**delay}
    assert sp.cancel((level * branch.diff(level) / branch).subs(change) - speed) == 0
    derivative = char.diff(level).subs(phase, branch).subs(change)
    assert sp.cancel(derivative - level**delay * (1 - coupling * circle) * speed) == 0
    ratio = ((level - coupling * branch) / (split * branch)).subs(change)
    assert sp.cancel(ratio * ratio.subs(circle, 1 / circle) - poisson) == 0
    total = 1 + coupling**2 + delay * split**2
    scale = (total + sp.sqrt(total**2 - 4 * coupling**2)) / 2
    root = coupling / scale
    assert 0 < root < 1
    assert sp.cancel(speed * denominator - scale * (1 - root * circle) * (1 - root / circle)) == 0

    def log_average(radius, pole):
        return sp.log(1 - radius * pole)

    def log_speed(pole):
        return sp.log(scale) + 2 * (log_average(root, pole) - log_average(coupling, pole))

    weighted = log_speed(0) + delay * log_speed(coupling)
    entropy = (weighted - delay * (sp.log(split**2) - 2 * log_average(coupling, coupling))) / size
    energy = (weighted + log_average(coupling, 0) + delay * log_average(coupling, coupling)) / size
    assert sp.simplify(entropy - energy) == 0
    grid = np.exp(2j * np.pi * np.arange(4096) / 4096)
    kernel = float(split)**2 / abs(1 - float(coupling) * grid)**2
    jac = 1 + delay * kernel
    assert abs(np.mean(jac * np.log(jac) - delay * kernel * np.log(kernel)) / size - float(entropy)) < 1e-13
    assert abs(np.mean(jac * np.log(jac * abs(1 - float(coupling) * grid))) / size - float(energy)) < 1e-13
    target = sp.log(scale) + delay * (2 * sp.log(1 - coupling**2 / scale) - sp.log(split**2)) / size
    assert sp.simplify(entropy - target) == 0
    if size == 2:
        assert sp.simplify(target - sp.log(sp.Rational(9, 5))) == 0
        target = sp.log(sp.Rational(9, 5))
    return {'formula': str(target), 'entropy': float(entropy), 'energy': float(energy)}


def constants():
    radius, time, window = sp.symbols('radius time window', positive=True)
    power = sp.symbols('power', integer=True, positive=True)
    cosine = sp.summation(radius**power / power, (power, 1, sp.oo)).subs(radius, sp.Rational(9, 25))
    assert sp.simplify(sp.log(sp.Rational(16, 25)) + 2 * cosine + sp.log(sp.Rational(16, 25))) == 0
    assert sp.integrate((sp.sin(window) / window)**2, (window, 0, sp.oo)) == sp.pi / 2
    for size in (2, 3, 4, 8, 16, 32):
        ratio = sum(time**index for index in range(size))
        assert sp.limit((sp.log(size) - sp.log(ratio)) / (-sp.log(time)), time, 1) == sp.Rational(size - 1, 2)
        assert sp.simplify(sp.integrate((1 - window / size) / window, (window, 1, sp.Rational(size, 2)))
                           - sp.log(sp.Rational(size, 2)) + sp.Rational(1, 2) - sp.Rational(1, size)) == 0
    integral = sum(sp.integrate(4 * (window / 4 - offset) * (1 + offset - window / 4) / window**2,
                                (window, max(1, 4 * offset), 4 * (offset + 1))) for offset in (0, 1))
    assert sp.simplify(integral - 5 * sp.log(2) + sp.Rational(11, 4)) == 0
    remainder = sp.expand_log(integral - sp.log(4), force=True)
    assert sp.simplify(remainder - 3 * sp.log(2) + sp.Rational(11, 4)) == 0
    bounds = [-2 * sp.E / (sp.E - 1) - 8 * sp.E / 3, sp.Rational(1, 2) + sp.E + 8 * sp.E / sp.pi**2]
    assert [round(float(value), 6) for value in bounds] == [-10.412705, 5.421638]
    return {'cycle_R': str(remainder), 'bounds': list(map(float, bounds))}


def haar(size):
    real, imag = rng.normal(size=(2, size, size))
    frame, upper = np.linalg.qr(real + 1j * imag)
    frame *= np.diag(upper) / abs(np.diag(upper))
    assert not np.allclose(frame, frame.T)
    return frame


def torus():
    edges = [(row, col, sign) for row in range(4) for col in range(4) for sign in (-1, 1)]
    scatter = np.zeros((32, 32))
    for source, (row, col, sign) in enumerate(edges):
        if (row + col) % 2:
            row = (row + sign) % 4
        else:
            col = (col + sign) % 4
        for turn in (-1, 1):
            scatter[edges.index((row, col, turn)), source] = turn if sign == 1 else 1
    return scatter.astype(int)


def check(name, scatter, bounds, draws=DRAWS):
    size = len(scatter)
    assert np.allclose(scatter.conj().T @ scatter, np.eye(size))
    left, right = np.triu_indices(size, 1)
    times = np.unique([.125, .5, 1 - 1 / size, .99])
    modes = np.arange(1, 32 * size + 1)
    results, powers = [], []
    for batch in range(draws // 128):
        phases = np.exp(2j * np.pi * rng.random((128, size, 1)))
        levels, vectors = np.linalg.eig(phases * scatter)
        angles = np.angle(levels)
        entropy = entr(abs(vectors)**2).sum(axis=(1, 2)) / size
        delta = angles[:, left] - angles[:, right]
        chords = 4 * np.sin(delta / 2)**2
        energy = np.log(chords).sum(axis=1) / size
        distances = size * np.arccos(np.clip(np.cos(delta), -1, 1)) / (2 * np.pi)
        lower = np.maximum(1, distances)
        end = size / 2
        integral = np.log(end) - end + 1 + 2 / size * (
            np.log(end / lower) + distances / end - distances / lower).sum(axis=1)
        columns = [entropy, energy, entropy - energy, entropy + integral - np.log(size), integral]
        for time in times:
            denominator = (1 - time)**2 + time * chords
            info = np.log(denominator).sum(axis=1) / size
            slope = 1 - (1 - time) * ((chords - 2 * (1 - time)) / denominator).sum(axis=1) / size
            columns.extend([entropy - info, slope])
        results.append(np.column_stack(columns))
        traces = np.exp(1j * angles[:, :, None] * modes).sum(axis=1)
        powers.append(abs(traces)**2 / size)
    data = np.vstack(results)
    form = np.vstack(powers)
    mean = data.mean(axis=0)
    error = data.std(axis=0, ddof=1) / np.sqrt(draws)
    assert abs(mean[2]) < 6 * error[2] + 1e-12
    assert bounds[0] <= mean[3] <= bounds[1]
    diagnostics = []
    for index, time in enumerate(times):
        for position, bound in [(5 + 2 * index, -(size - 1) * np.log(time) / 2), (6 + 2 * index, 1)]:
            assert -6 * error[position] - 1e-12 <= mean[position] <= bound + 6 * error[position] + 1e-12
        start = 5 + 2 * index
        diagnostics.append(dict(t=time, gap=mean[start], gap_se=error[start],
                                scaled_slope=mean[start + 1], slope_se=error[start + 1]))
        if time <= 1 - 1 / size:
            series = form.mean(axis=0) @ (time**modes / modes)
            assert abs(series + np.log1p(-time) + mean[0] - mean[start]) < 1e-10
    average = form.mean(axis=0)
    assert np.all(average.cumsum() <= np.e * modes)
    assert np.all((average / modes**2)[::-1].cumsum()[::-1][1:] <= 4 * np.e / modes[:-1])
    frequency = np.pi * modes / size

    def primitive(point):
        return frequency * sici(2 * frequency * point)[0] - np.sin(frequency * point)**2 / point

    spectral = 2 * size / np.pi**2 * (primitive(end) - primitive(1)) / modes**2
    assert -1e-10 < mean[4] - average @ spectral < 8 * np.e / (32 * np.pi**2)
    if name == 'cycles':
        assert np.allclose(data[:, 0], np.log(4))
        assert abs(mean[4] - (5 * np.log(2) - 2.75)) < 6 * error[4]
    if name == 'CC':
        assert abs(average[3] - .5) < 6 * form[:, 3].std() / np.sqrt(draws)
    return dict(ensemble=name, size=size, H=mean[0], E=mean[1], difference=mean[2],
                paired_se=error[2], R=mean[3], J=mean[4], K4=average[3], times=diagnostics)


def plaquettes(matrix):
    assert np.array_equal(matrix.T @ matrix, 2 * np.eye(32))
    coefficients = Counter()
    for start in range(32):
        paths = [((start,), 1)]
        for step in range(4):
            paths = [(path + (dest,), weight * matrix[dest, path[-1]])
                     for path, weight in paths for dest in np.flatnonzero(matrix[:, path[-1]])]
        for path, weight in paths:
            if path[-1] == start:
                coefficients[tuple(sorted(path[:-1]))] += int(weight)
    assert len(coefficients) == 16 and all(abs(value) == 4 for value in coefficients.values())
    moment = sp.Rational(sum(value**2 for value in coefficients.values()), 16 * 32)
    assert moment == sp.Rational(1, 2)
    return str(moment)


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    exact_checks()
    grid = 2 * np.pi * np.arange(32768) / 32768 + .1729
    for radius in (0, .25, .8, .95, .99):
        density = (1 - radius**2) / abs(1 - radius * np.exp(1j * grid))**2
        assert abs(density.mean() - 1) < 1e-10
        assert abs(np.mean(density * np.log(density)) + np.log1p(-radius**2)) < 1e-10
    network = torus()
    exact = constants()
    exact.update(coupled={str(size): coupled(size) for size in (2, 3)}, CC_K4=plaquettes(network))
    bounds = exact['bounds']
    print('Exact checks passed; uniform bounds:', bounds, flush=True)
    rows = [check('Haar', haar(size), bounds) for size in (2, 3, 4, 8, 16, 32)]
    rows.extend([check('CC', network / np.sqrt(2), bounds),
                 check('cycles', np.kron(np.eye(4), np.roll(np.eye(4), 1, axis=0)), bounds),
                 check('diagonal', np.eye(8), bounds),
                 check('polygon', np.roll(np.eye(8), 1, axis=0), bounds)])

    def rounded(value):
        if isinstance(value, dict):
            return {key: rounded(item) for key, item in value.items()}
        if isinstance(value, list):
            return [rounded(item) for item in value]
        if isinstance(value, float):
            return round(float(value), 12) or 0.0
        return value

    result = dict(seed=SEED, draws_per_ensemble=DRAWS, exact=exact, ensembles=rounded(rows))
    output = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_bytes((json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + '\n').encode())
    print('ALL CHECKS PASSED: exact identities and 10 ensembles × 4096 draws')


if __name__ == '__main__':
    main()

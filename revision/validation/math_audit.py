"""Independent mathematical checks, NOT execution of the MATLAB solvers.

Run: python revision/validation/math_audit.py
Requires NumPy and SciPy. Checks the tensor objective/gradient, corrected
ridge-column solution, reference descent, and last-block cache dependency.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import check_grad

rng = np.random.default_rng(35512)
dims = (5, 6, 4)
rank = 3
xi = 1e-3
factors = [rng.random((d, rank)) for d in dims]
truth = [rng.random((d, rank)) for d in dims]


def reconstruct(u):
    return np.einsum("ir,jr,kr->ijk", *u)


y = reconstruct(truth) + 0.01 * rng.standard_normal(dims)
offsets = np.r_[0, np.cumsum(np.array(dims) * rank)]


def pack(u):
    return np.concatenate([a.ravel(order="F") for a in u])


def unpack(x):
    return [x[offsets[n]:offsets[n+1]].reshape((d, rank), order="F")
            for n, d in enumerate(dims)]


def objective(u):
    e = reconstruct(u) - y
    return 0.5 * np.sum(e*e) + 0.5 * xi * sum(np.sum(a*a) for a in u)


def gradient(u):
    e = reconstruct(u) - y
    return [np.einsum("ijk,jr,kr->ir", e, u[1], u[2])+xi*u[0],
            np.einsum("ijk,ir,kr->jr", e, u[0], u[2])+xi*u[1],
            np.einsum("ijk,ir,jr->kr", e, u[0], u[1])+xi*u[2]]


def contractions(u, mode):
    signatures = ["ijk,jr,kr->ir", "ijk,ir,kr->jr", "ijk,ir,jr->kr"]
    other = [n for n in range(3) if n != mode]
    p = np.einsum(signatures[mode], y, u[other[0]], u[other[1]])
    q = (u[other[0]].T @ u[other[0]]) * (u[other[1]].T @ u[other[1]])
    return p, q


def reference(u):
    u = [a.copy() for a in u]
    energy = 0.0
    for n in range(3):
        p, q = contractions(u, n)
        for r in range(rank):
            old = u[n][:, r].copy()
            linear = p[:, r] - u[n] @ q[:, r] + old*q[r, r]
            u[n][:, r] = np.maximum(linear, 0)/(q[r, r]+xi)
            energy += np.sum((u[n][:, r]-old)**2)
    return u, energy


x = pack(factors)
grad_error = check_grad(lambda z: objective(unpack(z)),
                        lambda z: pack(gradient(unpack(z))), x,
                        epsilon=1e-6)/max(1, np.linalg.norm(pack(gradient(factors))))
assert grad_error < 1e-5
base, energy = reference(factors)
drop = objective(factors)-objective(base)
assert drop >= 0.5*xi*energy-1e-12

p, q = contractions(factors, 2)
w = rng.random(factors[2].shape)*2
cached = 0.5*np.sum(y*y)-np.sum(w*p)+0.5*np.sum((w.T@w)*q)
direct = 0.5*np.sum((reconstruct([factors[0], factors[1], w])-y)**2)
assert abs(cached-direct) < 1e-11

ridge_expected = 3/(2+0.5)
old_update = 10+(3-2*10)/(2+0.5)
assert abs(ridge_expected-1.2) < 1e-15 and abs(old_update-ridge_expected)>1

report = {
    "scope": "Independent Python checks of mathematics; MATLAB and external solvers not run",
    "passed": True,
    "relative_finite_difference_gradient_error": float(grad_error),
    "reference_decrease": float(drop),
    "reference_descent_lower_bound": float(0.5*xi*energy),
    "last_block_cache_absolute_error": float(abs(cached-direct)),
    "ridge_scalar_exact_solution": float(ridge_expected),
    "old_ridge_update_result": float(old_update),
}
destination = Path(__file__).with_name("math_audit_results.json")
destination.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
print(json.dumps(report, indent=2))

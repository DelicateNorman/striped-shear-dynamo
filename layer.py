"""Exploratory finite differences on a line with artificial distant endcaps."""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs


def matrix(h, m, L, dy, q, alpha, g):
    n = round(2 * L / dy) - 1
    dy = 2 * L / (n + 1)
    y = -L + np.arange(1, n + 1) * dy
    J = 2 * m + 1
    eye = sp.eye(J)
    P = sp.diags(1j * (np.arange(-m, m + 1) + alpha))
    shift = sp.diags([1.0], [-1], shape=(J, J))
    ramp = sp.diags(np.exp(1j * y))

    def K(a, b):
        return sp.kron(a, b, format="csc")

    T = K(ramp, shift)
    B = sp.eye(n * J) + h * (T + T.getH()) / 2
    W = 1j * h * (T - T.getH()) / 2
    dx = K(sp.eye(n), P)
    d = K(sp.diags([-1.0, 1.0], [-1, 1], shape=(n, n)), eye) / (2 * dy)
    d2 = K(sp.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n, n)), eye) / dy**2
    base = B @ (d2 + dx @ dx - q**2 * sp.eye(n * J)) - K(sp.diags(g * y), P)
    return sp.bmat(
        [[base + W @ d, g * sp.eye(n * J) - W @ dx], [-W @ d, base + W @ dx]],
        format="csc",
    )


def run(h, m, L, dy, kappa=0.213758305, beta=0.0, g=1):
    q = kappa * h**2
    alpha = beta * h**6
    M = matrix(h, m, L, dy, q, alpha, g)
    vals, vectors = eigs(
        M,
        k=4,
        sigma=0.03 * h**4,
        tol=1e-10,
        v0=np.random.default_rng(360).normal(size=M.shape[0]),
    )
    j = np.argmax(vals.real)
    vec = vectors[:, j]
    res = np.linalg.norm(M @ vec - vals[j] * vec) / np.linalg.norm(vec)
    print(
        f"h {h:g} m {m} L {L:g} dy {dy:g} beta {beta:g} g {g:d}: scaled {vals[j] / h**4:.10g} residual {res:.2g}",
        flush=True,
    )
    return vals[j] / h**4


if __name__ == "__main__":
    for h in [0.7, 0.5, 0.35]:
        L = round(32 / h**2)
        for M, step in [(3, 0.4), (4, 0.2), (4, 0.1)]:
            run(h, M, L, step)
        run(h, 4, round(24 / h**2), 0.1)
    for beta in [0.001, 0.005, 0.01, -0.005]:
        run(0.7, 5, 65, 0.1, beta=beta)
    run(0.7, 5, 65, 0.1, g=-1)

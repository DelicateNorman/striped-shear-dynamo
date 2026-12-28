"""Two assemblies of a finite-torus Fourier section in the original magnetic problem."""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs


def assembly(N, h, m, r, k, residue=0):
    n = r * N
    j = 2 * n + 1
    i = 2 * m + 1
    q = k / N

    def K(A, B):
        return sp.kron(A, B, format="csc")

    def shift(s, size):
        return sp.diags(np.ones(size - s), -s, shape=(size, size))

    H = K(shift(1, i), shift(N, j))
    Z = K(sp.eye(i), shift(1, j))
    X = K(sp.diags(np.arange(-m, m + 1) + residue / N), sp.eye(j))
    Y = K(sp.eye(i), sp.diags(np.arange(-n, n + 1) / N))
    A = sp.eye(i * j) + h / 2 * (H + H.T)
    G = (Z + Z.T) * 0.5
    flow = -N / 2 * (Z - Z.T) @ X
    # Suppress a common i in curl and divergence.
    D = sp.hstack([X, Y], format="csc")
    W = sp.hstack([-Y, X], format="csc")
    trans = sp.bmat([[flow, G], [None, flow]], format="csc")
    op = (
        trans
        - sp.vstack([A @ X, A @ Y]) @ D
        - W.T @ A @ W
        - q**2 * sp.block_diag([A, A])
    )
    # Independently take the three-component curl twice and eliminate B_z.
    assert k != 0
    eye = sp.eye(i * j)
    rot = sp.bmat([[None, -q * eye, Y], [q * eye, None, -X], [-Y, X, None]], format="csc")
    E = sp.vstack([sp.eye(2 * i * j), -D / q])
    direct = trans + (rot @ sp.block_diag([A, A, A]) @ rot @ E).tocsc()[: 2 * i * j, :]
    err = sp.linalg.norm(direct - op) / sp.linalg.norm(op)
    assert err < 5e-14
    return op.tocsc(), err


def run(N, h, m, r, k, residue=0):
    L, diff = assembly(N, h, m, r, k, residue)
    vals, B = eigs(
        L,
        k=4,
        sigma=0.03 * h**4,
        tol=2.0e-11,
        v0=np.random.default_rng(36).normal(size=L.shape[0]),
    )
    j = np.argmax(vals.real)
    err = np.linalg.norm(L @ B[:, j] - vals[j] * B[:, j]) / np.linalg.norm(B[:, j])
    print(
        f"torus N {N} h {h} m {m} r {r} k {k} R {residue}: scaled {vals[j] / h**4:.9g}, residual {err:.3g}, assembly {diff:.3g}",
        flush=True,
    )
    return vals[j] / h**4


if __name__ == "__main__":
    for n, h, k in [(40, 0.7, 4), (80, 0.5, 4), (160, 0.35, 4)]:
        for m, r in [(3, 5), (5, 7)]:
            run(n, h, m, r, k)

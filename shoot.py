"""Finite open-window diagnostic, not a stability certificate."""

import numpy as np
from scipy.integrate import solve_ivp


def shoot(k, ell, N=4, rtol=1.0e-10):
    j = np.arange(-N, N + 1)
    n = len(j)

    def rhs(t, z):
        u, p = z.reshape(2, n, 2 * n)
        a = (1 / np.sinh(k) ** 2 + np.cosh(np.clip(t - k * j, -340, 340)) ** -2)[
            :, None
        ] * u
        f = -(2 + ell) * a
        f[1:] += a[:-1]
        f[:-1] += a[1:]
        return np.stack([p, f]).ravel()

    r = solve_ivp(
        rhs,
        (-k / 2, k / 2),
        np.eye(2 * n).ravel(),
        method="DOP853",
        max_step=1.0,
        rtol=rtol,
        atol=rtol * 1e-2,
    )
    assert r.success
    M = r.y[:, -1].reshape(2, n, 2, n)
    M[:, :-1] = M[:, 1:].copy()
    M[:, -1] = 0
    a = min(0.72 * k, 4.0)
    M *= np.exp(a * (j[:, None, None] - j[None, None, :]))
    e = np.linalg.eigvals(M.reshape(2 * n, 2 * n))
    return e[np.argsort(-abs(e))]

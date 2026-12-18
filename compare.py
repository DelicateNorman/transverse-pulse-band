"""Floating diagnostics for the line pulse and one-site scattering problem."""

from shoot import np, shoot, solve_ivp
from scipy.special import digamma
from scipy.optimize import brentq, minimize_scalar


def law(ell):
    degree = np.sqrt(2.25 + ell) - 0.5
    beta = -2 * np.sin(np.pi * degree) / np.pi
    alpha = np.cos(np.pi * degree) - beta * (np.euler_gamma + digamma(1 + degree))
    return alpha, beta


def threshold(ell):
    a, b = law(ell)
    d = 2 + ell
    return (2 - 2 * a + d + (2 - 2 * a) / d) / b


def one_site(ell):
    def rhs(t, y):
        return [y[1], -(2 + ell) * y[0] / np.cosh(t) ** 2]

    T = 25
    y = solve_ivp(
        rhs, (-T, T), [1, 0], rtol=3.0e-13, atol=5.0e-15, method="DOP853", max_step=0.25
    )
    u, p = y.y[:, -1]
    return np.array([u - T * p, p])


def compare():
    gaps = [max(abs(one_site(ell) - law(ell))) for ell in np.linspace(0, 4, 33)]
    print("33 scattering checks max discrepancy", max(gaps), flush=True)
    approx = minimize_scalar(threshold, bounds=(0.1, 3.9), method="bounded")
    print("isolated minimum", approx.x, approx.fun)
    for k in (12.91, 12.911, 13):
        print(
            "ell=2", k, [shoot(k, 2, j, 2e-12)[0].real for j in (2, 4, 7)], flush=True
        )
    for j in [2, 4, 7]:

        def root(ell):
            return brentq(lambda k: abs(shoot(k, ell, j, 2.0e-12)[0]) - 1, 12.6, 13.4)

        ans = minimize_scalar(
            root, bounds=(1.95, 2.05), method="bounded", options={"xatol": 1e-7}
        )
        print("window", 2 * j + 1, "ell", ans.x, "k", ans.fun, flush=True)
    for k in [14, 20, 35, 60, 120]:

        def obj(ell):
            return abs(shoot(k, ell, 3)[0]) - 1

        left = brentq(obj, 1 / k, 2)
        right = brentq(obj, 2, 4)
        print(
            "edges", k, left, right, "rescaled", k * left, k * (4 - right), flush=True
        )


if __name__ == "__main__":
    compare()

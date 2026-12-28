"""Independent numerical checks for the singular coupling and phase penalty."""

import mpmath as mp


def kernel(a, b):
    return mp.quad(
        lambda t: mp.sqrt(t) * mp.exp(-a * t - b * b * t**3 / 12),
        [0, 1, 10, 100, mp.inf],
    ) / (2 * mp.sqrt(mp.pi))


def airy(a, b):
    c = (1j * b) ** (mp.mpf(1) / 3)

    def G(x):
        def log_derivative(r):
            arg = x / r**2
            return r * mp.airyai(arg, 1) / mp.airyai(arg)

        return -1 / (log_derivative(c) + log_derivative(mp.conj(c)))

    return -mp.diff(G, a)


def stripe(g, R):
    # Symmetric Y integral of the real part of the positive stripe tone,
    # using exp(-|Y|/R) and t=tan(theta)/R.
    def fun(theta):
        t = abs(mp.tan(theta)) / R
        return mp.exp(-2 * t + g * t * t - t**3 / 3)

    return mp.quad(fun, [0, mp.pi / 4, mp.atan(R), mp.pi / 2])


def run():
    mp.mp.dps = 52
    k = (mp.mpf(2) / 3) ** mp.mpf("1.5") * mp.pi / 8
    z = mp.pi**2 / 432
    a = z + k * k
    print("kappa", mp.nstr(k, 24), "growth", mp.nstr(z, 24))
    peak = kernel(a, mp.mpf(0))
    assert abs(mp.pi * k * k / 2 * peak - 1) < mp.mpf("1e-44")
    for t in ["0.001", "0.004", "0.01", "0.05"]:
        b = mp.mpf(t)
        heat = kernel(a, b)
        independent = airy(a, b)
        assert abs(heat - independent) < mp.mpf("1e-40")
        print(
            "beta",
            t,
            "ratio",
            mp.nstr(heat / peak, 16),
            "absolute discrepancy",
            mp.nstr(abs(heat - independent), 4),
        )
    for g in [1, -1]:
        for R in [100, 10000, 1000000]:
            val = stripe(g, R)
            print("shear", g, "Abel scale", R, "coupling", mp.nstr(val, 17))
            assert 0 < mp.pi / 2 - val < 4 * mp.log(R) / R


if __name__ == "__main__":
    run()

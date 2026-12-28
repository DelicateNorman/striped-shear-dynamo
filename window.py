"""Rational exclusions for the limiting dispersion relation, not the full dynamo."""

from fractions import Fraction as F
import argparse


def pi_bounds():
    def arctan(x):
        low = sum(F((-1) ** i, x ** (2 * i + 1) * (2 * i + 1)) for i in range(20))
        return low, low + F(1, 41 * x**41)

    a, b = arctan(5)
    c, d = arctan(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


PL, PU = pi_bounds()
X = F(228, 10_000)
K0, K1 = F(205, 1000), F(225, 1000)
B = F(4, 1000)


def square(x, k):
    return PU**2 * k**4 / (64 * (x + k * k) ** 3)


def loss_bound(x, k, b):
    # tail of Gamma(3/2) at 1 is at least 2/(e sqrt(pi)) > 2/5
    z = b * b / (12 * (x + k * k) ** 3)
    return 1 - F(2, 5) * z / (1 + z)


def excludes(x, k, b):
    if not all(isinstance(t, F) for t in [x, k, b]) or x <= 0:
        raise ValueError
    return square(x, k) * loss_bound(x, k, b) ** 2 < 1


def check():
    assert PL > 3 and PU < F(22, 7)
    assert (F(11, 4) ** 2) * PU < 25
    # e <= 1+1+1/2+(1/6)/(1-1/4)
    assert F(5, 2) + F(2, 9) < F(11, 4)
    assert K0 * K0 < 2 * X < K1 * K1
    assert square(X, K0) < 1 and square(X, K1) < 1
    assert PU**2 / (432 * X) * loss_bound(X, K1, B) ** 2 < 1
    # For x >= X freeze the undamped integrand at X before the loss estimate.
    assert PL**2 / 432 > F("0.02284630648400")
    assert PU**2 / 432 < F("0.02284630648401")
    for args in [
        (X, K0, 0),
        (X, K1, 0),
        (X, K1, -B),
        (X, F("0.214"), B),
        (X, F("0.214"), -B),
        (X, 0, 0),
        (F("0.023"), F("0.214"), 0),
    ]:
        assert excludes(*map(F, args))
    assert not excludes(X, F("0.214"), F(0))
    print("scaled optimum in (0.02284630648400, 0.02284630648401)")
    print("at real growth >= 0.0228: 0.205 < |kappa| < 0.225, |beta| < 0.004")
    print("7 exclusions, 1 interior control")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--trial", nargs=3, type=F, metavar=("REAL", "KAPPA", "BETA"))
    args = p.parse_args()
    check()
    if args.trial:
        print(
            "excluded by necessary bound" if excludes(*args.trial) else "inconclusive"
        )

"""Exact finite fixtures for §§24–25. The test node z=1 is synthetic, not an Artin zero.

G_m=(C2)^m, quotient by the last bits. Transform convention: normalized group
average of character times function. Decay/costs chosen to make the mechanism
visible, not proxies for actual arithmetic conductor-dependent weights.
"""
from fractions import Fraction as Q
from itertools import product


def character(g, i):
    return 1 if not (g & (1 << i)) else -1


def average(values):
    return Q(sum(values), len(values))


def packet(g, n, a):
    return sum(a[i] * character(g, i) for i in range(n))


def xor_product(f, h):
    return [average([f[g ^ j] * h[j] for j in range(len(f))]) for g in range(len(f))]


def tower(m):
    a = [Q(1, 8 ** (k + 1)) for k in range(m)]
    f = [packet(g, m, a) for g in range(2 ** m)]
    h = [2 * v for v in f]
    conv = xor_product(f, h)
    count = 0
    energies = []
    for n in range(1, m + 1):
        N = 2 ** n
        fn = [average(f[g::N]) for g in range(N)]
        hn = [average(h[g::N]) for g in range(N)]
        cn = [average(conv[g::N]) for g in range(N)]
        assert fn == [packet(g, n, a) for g in range(N)]
        assert hn == [2 * v for v in fn]
        assert cn == xor_product(fn, hn)
        assert cn == [sum(2 * a[k] ** 2 * character(g, k) for k in range(n)) for g in range(N)]
        # Widths (1,2,4): (dH_13/dt)/i = -3 conv at the positive packet.
        for k in range(n):
            coefficient = -3 * average([cn[g] * character(g, k) for g in range(N)])
            assert coefficient == -6 * a[k] ** 2
        # Both signs occur, factor 1/2 per edge, scalar irreps.
        energy = average([u*u + v*v for u, v in zip(fn, hn)])
        assert energy == 5 * sum(x*x for x in a[:n])
        energies.append(energy)
        count += N
    assert all(x < y for x, y in zip(energies, energies[1:]))
    budget = 2 * sum(2 ** (k + 1) * v for k, v in enumerate(a))
    assert budget < Q(2, 3)
    print(f"six-level quotient/convolution/interaction identities: {count} labels checked")
    print(f"finite normalized energy={energies[-1]}; infinite limit=5/63")
    print(f"toy budget / amplitude={budget}; infinite limit=2/3")


def templates():
    # Gaussian mass-free template ψ=(∂_s²−1/4)e^(−s²)/W(1), with
    # W(z)=−(z²+1/4)sqrt(π)e^(−z²/4). The nonzero factors cancel in
    # W(1)/W(1); its two mass zeros follow from the exact polynomial.
    factor = lambda squared: -(squared + Q(1, 4))
    assert factor(-Q(1, 4)) == 0 and factor(1) == -Q(5, 4)
    assert factor(1) / factor(1) == 1
    # Synthetic disk ordinates. t=w² and t=−σ² at either mass node.
    nodes = [Q(1, 3), Q(1, 2), Q(3, 4)]
    sigma2 = Q(1, 25)
    def P(t, k):
        y = t * (t + sigma2) / (1 + sigma2*t)
        for b in nodes:
            if b != k:
                y *= (b*b - t) / (1 - b*b*t)
        return y
    for k in nodes:
        denominator = P(k*k, k)
        assert denominator
        assert P(0, k) == P(-sigma2, k) == 0
        for j, sign in product(nodes, [-1, 1]):
            u = P(j*j, k)/denominator
            assert u == int(k == j)
            assert sign*j*u/k == sign*int(k == j)
    print("mass polynomial and exact disk cardinal values: 3 targets, both signs, two mass nodes")
    # Positive translated-sech baseline vs normalized perturbation, amplitude 1e−4.
    # sech(s±π/2) ≥ exp(−|s|−π/2), and the baseline denominator is
    # F(i/2)cosh(π/4)=π sqrt(2) cosh(π/4). Hence baseline > exp(−|s|)/200.
    # |W(1)|>1 and |(4s²−9/4)exp(−s²+|s|)| < 13. All toy levels
    # have weighted perturbation ≤ 2·13·amplitude·Σ8^(−k)=26·amplitude/7.
    assert Q(26, 7 * 10_000) < Q(1, 200)
    print("protected positivity budget: 26/70000 < 1/200; frequency 1 is synthetic")


if __name__ == "__main__":
    tower(6)
    templates()

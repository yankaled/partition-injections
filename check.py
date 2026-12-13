"""Exact checks of the two injections, Python 3.9+, standard library only.

Run python3 check.py [maximum n] (default 60). The finite part of the
lattice lemma always runs. The tests of partitions are supplemental.
"""
from functools import lru_cache
from math import isqrt
import sys


def tri(l):
    return l * (l + 1) // 2


def gauss(l, nu):
    """Decode (l, nu) into a partition of T_l + 2|nu| into odd parts."""
    c = (l + 1) // 2 if l % 2 else -(l // 2)
    # Each odd part produces a pair. The two progressions add singletons.
    odds = [x for x in nu if x % 2] * 2
    # Even entries give a Durfee rectangle and its two side partitions.
    rho = [a // 2 for a in nu if a % 2 == 0]
    u, v = max(c, 0), max(-c, 0)
    while u < len(rho) and rho[u] >= v + 1:
        u, v = u + 1, v + 1
    rho.extend([0] * max(0, u - len(rho)))
    for i in range(u):
        odds.append(4 * (rho[i] - v + u - i - 1) + 1)
    for i in range(v):
        col = sum(x > i for x in rho[u:])
        odds.append(4 * (col + v - i - 1) + 3)
    assert sum(odds) == tri(l) + 2 * sum(nu)
    return tuple(sorted(odds, reverse=True))


def first(part):
    """Map unrestricted evens below distinct odds into the reverse multiplicity rules."""
    n = sum(part)
    k = sum(x % 2 for x in part)
    mu = tuple(y for i, x in enumerate(part)
               if (y := (x - max(0, 2 * (k-i) - 1)) // 2))
    assert k*k + 2 * sum(mu) == n
    if k != 2:
        l = k + (0, 0, 1, -1)[k % 4]
        return gauss(l, mu + (1,) * ((k*k - tri(l)) // 2))
    if 1 in mu:
        return gauss(3, mu[:-1])
    if 3 in mu:
        rem = list(mu)
        rem.remove(3)
        return gauss(4, tuple(rem))
    r = len(mu)
    if r <= 1:
        return (n,)
    odds = [2*x - 1 for x in mu]
    if r % 2:
        odds[0] += r - 3
        odds.append(5)
    else:
        odds[0] += r + 2
    return tuple(sorted(odds, reverse=True)) + (2,)


@lru_cache(None)
def labels(n):
    """Ordered by (weight, j, l), within each parity."""
    return sorted((b, j, l) for j in range(isqrt(n) + 1)
                  for l in range(isqrt(2*n) + 1)
                  if (b := j*j + tri(l)) <= n and b % 2 == n % 2)


def second(part):
    """Map arbitrary evens below odds into arbitrary odds below distinct evens."""
    n = sum(part)
    k = sum(x % 2 for x in part)
    mu = tuple(x // 2 for x in part if x > 1)
    b, j, l = labels(n)[k // 2]
    lam = gauss(l, mu + (1,) * ((k-b) // 2))
    assert lam.count(1) >= k-b and len(lam) >= j
    return tuple(x + max(0, 2 * (j-i) - 1) for i, x in enumerate(lam))


def partitions(n, ceiling):
    if n == 0:
        yield ()
        return
    for a in range(min(n, ceiling), 0, -1):
        for tail in partitions(n-a, a):
            yield (a,) + tail


def test_lattice():
    # Independent generation using c in Z, where T_l = 2c^2 - c.
    exceptions = []
    for r in (0, 1):
        pairs = sorted((w, j, 2*abs(c) - int(c > 0))
                       for j in range(32) for c in range(-23, 24)
                       if (w := j*j + 2*c*c - c) < 1024 and w % 2 == r)
        assert pairs == labels(1022+r)
        for i in range(512):
            k = 2*i + r
            b, j, l = pairs[i]
            assert b <= k
            if b+j > k:
                exceptions.append((k, b, j, l))
    assert exceptions == [(2, 2, 1, 1), (4, 4, 1, 2)]
    print("Index lemma, 0 through 1023. Exceptions (k, b, j, l):", exceptions)


def test_maps(limit):
    totals = [0, 0]
    for n in range(limit + 1):
        A, B, C, D, odd = set(), set(), set(), set(), set()
        for p in partitions(n, n):
            e = [x for x in p if x % 2 == 0]
            o = [x for x in p if x % 2]
            if not e:
                odd.add(p)
            if p == tuple(o + e):
                C.add(p)
                if len(o) == len(set(o)):
                    A.add(p)
                if len(e) == len(set(e)):
                    B.add(p)
            if p == tuple(e + o) and len(e) == len(set(e)):
                D.add(p)
        encoded = [gauss(l, nu) for l in range(isqrt(2*n)+1)
                   if tri(l) <= n and (n-tri(l)) % 2 == 0
                   for nu in partitions((n-tri(l))//2, n)]
        assert set(encoded) == odd and len(encoded) == len(odd)
        for i, (source, target, f, equal) in enumerate([
                (A, B, first, {0, 1, 4}), (C, D, second, {0, 1, 2, 4})]):
            image = {f(p) for p in source}
            assert len(image) == len(source) and image <= target, (i, n)
            assert (image == target) == (n in equal), (i, n)
            totals[i] += len(image)
    print('Gauss bijection, membership, injectivity and equality cases passed through n =', limit)
    print('Numbers of inputs checked for the first and second maps:', *totals)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so all checks are active.')
    test_lattice()
    test_maps(int(sys.argv[1]) if len(sys.argv) > 1 else 60)

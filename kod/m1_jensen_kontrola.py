# -*- coding: utf-8 -*-
"""
Kontrola wzoru Jessena–Tornehave'a użytego w kod/m1_jensen.py (konwencja T/2π i znak).
Dla OBCIĘTEGO iloczynu Eulera (p ≤ P, domyślnie 50) formy D = −20:
  F(s) = Σ_j Π_{p≤P} (1 − χ_{d1}(p)p^{−s})^{−1}(1 − χ_{d2}(p)p^{−s})^{−1}
liczymy zera w prostokącie [σ1, 4] × [0.5, T] zasadą argumentu (gęsta siatka, kontrola max|Δarg|) i porównujemy
N/T z −φ'(σ1)/(2π), gdzie φ(σ) = E log|F_rand(σ)| z losowymi fazami (MC, te same czynniki lokalne).
F jest prawie okresowa w t, więc J–T stosuje się dokładnie; zgodność potwierdza wzór i kod.
Użycie: python kod/m1_jensen_kontrola.py [T=20000] [P=50]
"""
import sys, math
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, "kod")
from m1_jensen import primes_upto, kronecker

T = float(sys.argv[1]) if len(sys.argv) > 1 else 20000.0
P = int(sys.argv[2]) if len(sys.argv) > 2 else 50
pairs = [(-4, 5), (-20, 1)]
primes = primes_upto(P)
pf = primes.astype(float)
logp = np.log(pf)
chi = [(np.array([kronecker(d1, int(p)) for p in primes], float),
        np.array([kronecker(d2, int(p)) for p in primes], float)) for d1, d2 in pairs]


def F(s):
    X = np.exp(-np.multiply.outer(s, logp))
    tot = 0
    for c1, c2 in chi:
        tot = tot + 1.0 / np.prod((1 - c1 * X) * (1 - c2 * X), axis=-1)
    return tot


def winding(corners, step):
    tot, mx = 0.0, 0.0
    for a, b in zip(corners, corners[1:] + corners[:1]):
        n = max(int(abs(b - a) / step), 2)
        pts = np.linspace(a, b, n, endpoint=False)
        ph = np.angle(F(pts))
        ph_next = np.angle(F(np.array([b])))[0]
        d = np.diff(np.concatenate([ph, [ph_next]]))
        d = (d + np.pi) % (2 * np.pi) - np.pi
        tot += d.sum(); mx = max(mx, np.abs(d).max())
    return tot / (2 * np.pi), mx


rng = np.random.default_rng(1)
S = 400000
ph = np.exp(1j * rng.uniform(0, 2 * np.pi, size=(S, len(primes))))
print("# kontrola J–T, D = -20, p ≤ %d, T = %.0f" % (P, T))
for s1 in (0.6, 0.7, 0.8, 1.0):
    X = ph * (pf ** (-s1))[None, :]
    tot = np.zeros(S, complex); totG = np.zeros(S, complex)
    for c1, c2 in chi:
        f1 = 1 - c1[None, :] * X; f2 = 1 - c2[None, :] * X
        Fj = 1.0 / np.prod(f1 * f2, axis=1)
        G = (-(c1[None, :] * X * logp[None, :] / f1) - (c2[None, :] * X * logp[None, :] / f2)).sum(axis=1)
        tot += Fj; totG += Fj * G
    val = np.real(totG / tot)
    c_mc = -val.mean() / (2 * np.pi); c_se = val.std() / math.sqrt(S) / (2 * np.pi)
    w, mx = winding([complex(s1, 0.5), complex(4.0, 0.5), complex(4.0, T), complex(s1, T)], 0.02)
    print("σ1 = %.2f: zasada argumentu N = %.3f (max|Δarg| = %.2f) ⇒ N/T = %.5f;  MC −φ'/(2π) = %.5f ± %.5f" % (
        s1, w, mx, w / (T - 0.5), c_mc, c_se), flush=True)

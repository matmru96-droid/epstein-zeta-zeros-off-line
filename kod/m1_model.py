# -*- coding: utf-8 -*-
"""
M1 (model zerowy, B §5): model macierzy losowych (Keating–Snaith / Bombieri–Hejhal) dla Z_Q na prostej.

Struktura (B §1): Z_Q(s) = (w/h) [ Σ_{χ rzeczywiste} L(s,χ_{d1}) L(s,χ_{d2}) + 2 Σ_{pary {ψ,ψ̄}} L(s,ψ) ],
bo L(s,ψ̄) = L(s,ψ) (N𝔞 = N𝔞̄): składowe zespolone wchodzą z wagą 2. Forma główna: wszystkie χ̄([Q]) = 1.
Każda ukończona składowa jest rzeczywista na prostej (wspólny czynnik Γ, liczba pierwiastkowa 1).

Model:
  L(1/2+it, χ_d) ~ R_n(θ) := Π_k 2 sin((θ − θ_k)/2), θ_k kąty własne CUE(n), n = round(log(t|d|/2π));
  L(1/2+it, ψ)   ~ R_N(θ), N = round(log(t²|D|/4π²)) = n1 + n2;  θ ↔ t (dθ/dt = 1).
R_n jest rzeczywista dla θ ∈ ℝ i całkowita; log|R_n| ma wariancję ~ (1/2) log n (odpowiednik Selberga).
Kąty własne centrowane (Σθ_k = 0, tj. SU(n)): wtedy R_n(θ) = (−i)^n z^{−n/2} Π(z − z_k) i wszystkie składowe mają
wspólną fazę wiodącą dla Im θ → ∓∞ (odpowiednik L_j(s) → 1 dla Re s → ∞ i wspólnego równania funkcyjnego);
bez tego warunku suma składowych o losowych fazach wiodących dawała zera bardzo daleko od prostej (artefakt, test 15.10.2026).
Suma składowych = z^{−N/2}·S(z), z = e^{iθ}, S wielomian stopnia N ⇒ dokładnie N zer w pasie okresowym;
zera poza osią w parach z, 1/z̄ (odpowiednik ρ, 1−ρ̄); Re ρ − 1/2 = log|z|.
Składowe są NIEZALEŻNE (założenie BH). Arytmetyka (wspólne fazy p^{−it}, czynniki Eulera) — poza modelem (M2).

Użycie (z katalogu głównego): python kod/m1_model.py [S=10000] [seed=20261015] [test] [rowny]
Wyjście: out/m1_rm.txt (tabele), out/m1_rm.json (pełne dane). UTF-8.
"""
import sys, time, json, math
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

FORMY =[-20, -24, -40, -52, -148, -84, -120, -228, -840, -23, -31, -59, -56]
T_MIN, T_MAX = 100.0, 1.0e6
M_GRID = 1024          # punkty siatki na okres 2π (kontrola zmian znaku, przecięcia |F1| = |F2|)
TOL = 1e-6             # |log|z|| < TOL ⇒ zero na prostej
BINS_Y = np.arange(0, 4.0001, 0.1)
BINS_S = np.arange(0, 3.0001, 0.1)


def reduced_forms(D):
    """Zredukowane formy pierwotne wyróżnika D < 0: (a,b,c), |b| ≤ a ≤ c, b ≥ 0 gdy |b| = a lub a = c."""
    res = []
    amax = int(math.isqrt(-D // 3)) + 1
    for a in range(1, amax + 1):
        for b in range(-a, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            res.append((a, b, c))
    return res


def prime_discriminants(D):
    """Rozkład fundamentalnego D na wyróżniki pierwsze: p* = (−1)^((p−1)/2) p dla p nieparzystych; −4, 8, −8."""
    m = abs(D)
    while m % 2 == 0:
        m //= 2
    odd = []
    x, p = m, 3
    while p * p <= x:
        if x % p == 0:
            odd.append(p if p % 4 == 1 else -p)
            while x % p == 0:
                x //= p
        p += 2
    if x > 1:
        odd.append(x if x % 4 == 1 else -x)
    ms = 1
    for q in odd:
        ms *= q
    two = D // ms
    assert two * ms == D and two in (1, -4, 8, -8), (D, odd, two)
    return odd + ([two] if two != 1 else [])


def genus_pairs(D):
    """Nieuporządkowane pary (d1, d2), d1·d2 = D, odpowiadające charakterom rodzajów (2^{μ−1} par)."""
    pd = prime_discriminants(D)
    mu = len(pd)
    pairs = set()
    for mask in range(1 << mu):
        d1 = 1
        for i in range(mu):
            if mask >> i & 1:
                d1 *= pd[i]
        d2 = D // d1
        pairs.add((min(d1, d2), max(d1, d2)) if abs(d1) != abs(d2) else (d1, d2))
    pairs = sorted(pairs, key=lambda p: (abs(p[0]), p))
    assert len(pairs) == 1 << (mu - 1), (D, pairs)
    return pairs


def structure(D):
    h = len(reduced_forms(D))
    pairs = genus_pairs(D)
    nreal = len(pairs)
    assert (h - nreal) % 2 == 0
    npairs = (h - nreal) // 2
    return h, pairs, npairs


def cue_angles(S, n, rng):
    """Kąty własne S niezależnych macierzy Haara U(n) (QR z Ginibre'a z poprawką faz)."""
    A = (rng.standard_normal((S, n, n)) + 1j * rng.standard_normal((S, n, n))) / math.sqrt(2.0)
    Q, R = np.linalg.qr(A)
    d = np.diagonal(R, axis1=1, axis2=2)
    Q = Q * (d / np.abs(d))[:, None, :]
    return np.angle(np.linalg.eigvals(Q))


def poly_from_roots(z):
    """Współczynniki Π_k (x − z_k), najwyższy stopień pierwszy; z: (S, n)."""
    S, n = z.shape
    c = np.zeros((S, n + 1), dtype=complex)
    c[:, 0] = 1.0
    for k in range(n):
        c[:, 1:k + 2] = c[:, 1:k + 2] - z[:, k:k + 1] * c[:, 0:k + 1]
    return c


def poly_mul(a, b):
    S, na = a.shape
    nb = b.shape[1]
    out = np.zeros((S, na + nb - 1), dtype=complex)
    for k in range(na):
        out[:, k:k + nb] += a[:, k:k + 1] * b
    return out


def real_form_component(S, sizes, N, rng):
    """Składowa rzeczywista: iloczyn CUE(n) po n ∈ sizes (Σ sizes = N). Zwraca współczynniki C·P(z) (S, N+1)."""
    coef = None
    for n in sizes:
        th = cue_angles(S, n, rng)
        th = th - th.mean(axis=1, keepdims=True)      # SU(n): Σθ_k = 0 ⇒ wspólna faza wiodąca wszystkich składowych
        P = poly_from_roots(np.exp(1j * th))
        coef = P if coef is None else poly_mul(coef, P)
    return coef * ((-1j) ** N)


def companion_roots(s):
    """Pierwiastki wielomianów s (S, N+1), najwyższy stopień pierwszy."""
    S, N1 = s.shape
    N = N1 - 1
    a = s[:, 1:] / s[:, 0:1]
    Cm = np.zeros((S, N, N), dtype=complex)
    Cm[:, 0, :] = -a
    idx = np.arange(N - 1)
    Cm[:, idx + 1, idx] = 1.0
    return np.linalg.eigvals(Cm)


def eval_on_grid(coef, N, theta):
    """Re[e^{−iNθ/2} Σ_m coef_m z^{N−m}] na siatce θ (M,) → (S, M)."""
    powers = np.exp(1j * np.outer(theta, N - np.arange(N + 1)))     # (M, N+1)
    val = coef @ powers.T                                            # (S, M)
    return np.real(np.exp(-0.5j * N * theta)[None, :] * val)


def circ_dist(a, b):
    d = np.abs(a - b) % (2 * np.pi)
    return np.minimum(d, 2 * np.pi - d)


PODZIAL = "rodzaj"   # rozmiary czynników CUE: 'rodzaj' = round(log(t|d_i|/2π)); 'rowny' = N//2, N − N//2 (wariant kontrolny)


def sample_cell(D, N, S, rng, want_p3):
    h, pairs, npairs = structure(D)
    comps = []
    for (d1, d2) in pairs:
        n1 = N // 2 if PODZIAL == "rowny" else int(round(N / 2 + 0.5 * math.log(abs(d1) / abs(d2))))
        n1 = min(max(n1, 1), N - 1)
        comps.append(((n1, N - n1), 1.0))
    for _ in range(npairs):
        comps.append(((N,), 2.0))
    coefs = [real_form_component(S, sz, N, rng) * w for (sz, w) in comps]
    s = coefs[0].copy()
    for c in coefs[1:]:
        s += c
    z = companion_roots(s)
    lz = np.log(np.abs(z))
    on = np.abs(lz) < TOL
    amb = ((np.abs(lz) >= TOL * 0.1) & (np.abs(lz) < TOL * 10)).sum()
    n_on = on.sum(axis=1)
    right = lz > TOL
    n_off = 2 * right.sum(axis=1)
    bad = int((n_on + n_off != N).sum())
    # kontrola: zmiany znaku funkcji rzeczywistej na siatce
    theta = np.linspace(0, 2 * np.pi, M_GRID, endpoint=False)
    Zg = eval_on_grid(s, N, theta)
    sg = np.sign(Zg)
    sg_ext = np.concatenate([sg, ((-1) ** N) * sg[:, :1]], axis=1)   # Z(θ+2π) = (−1)^N Z(θ)
    sc = (sg_ext[:, 1:] != sg_ext[:, :-1]).sum(axis=1)
    mismatch = int((sc != n_on).sum())
    # P2: y = d·N/2 (d = Re ρ − 1/2 = log|z| > 0)
    d = lz[right]
    y = d * N / 2
    # P4: odstępy zer na prostej, w jednostkach 2π/N
    th_on = np.where(on, np.angle(z), np.nan)
    sp_all, r_all = [], []
    for i in range(S):
        t = np.sort(th_on[i][~np.isnan(th_on[i])])
        if len(t) < 2:
            continue
        gaps = np.diff(np.concatenate([t, [t[0] + 2 * np.pi]])) * N / (2 * np.pi)
        sp_all.append(gaps)
        g2 = np.concatenate([gaps, gaps[:1]])
        r_all.append(np.minimum(g2[:-1], g2[1:]) / np.maximum(g2[:-1], g2[1:]))
    sp = np.concatenate(sp_all) if sp_all else np.zeros(0)
    rr = np.concatenate(r_all) if r_all else np.zeros(0)
    out = dict(
        D=D, N=N, h=h, ncomp=len(comps), sizes=[list(sz) for sz, _ in comps], S=S,
        t_equiv=2 * math.pi * math.exp(N / 2) / math.sqrt(abs(D)),
        f_off=float(n_off.sum() / (S * N)), f_se=float(np.std(n_off / N) / math.sqrt(S)),
        n_off_pairs=int(right.sum()), bad=bad, ambiguous=int(amb), mismatch_signchanges=mismatch,
        y_q=[float(np.quantile(y, q)) for q in (0.25, 0.5, 0.75, 0.9)] if len(y) else None,
        y_mean=float(y.mean()) if len(y) else None, y_max=float(y.max()) if len(y) else None,
        y_hist=np.histogram(y, bins=BINS_Y)[0].tolist(), y_over4=int((y > 4).sum()),
        d_gt=[int((d > c).sum()) for c in (0.1, 0.25, 0.5)],
        s_mean=float(sp.mean()) if len(sp) else None, s_var=float(sp.var()) if len(sp) else None,
        s_lt=[float((sp < c).mean()) for c in (0.25, 0.5)] if len(sp) else None,
        s_hist=np.histogram(sp, bins=BINS_S)[0].tolist(), s_over3=int((sp > 3).sum()),
        r_mean=float(rr.mean()) if len(rr) else None, n_sp=int(len(sp)),
    )
    if want_p3 and len(comps) == 2:
        F1 = eval_on_grid(coefs[0], N, theta)
        F2 = eval_on_grid(coefs[1], N, theta)
        g = np.abs(F1) - np.abs(F2)
        sgn = np.sign(g)
        cross = (sgn != np.roll(sgn, -1, axis=1))          # przecięcie między θ_k i θ_{k+1}
        dists, dists_rand = [], []
        unit = 2 * np.pi / N
        for i in range(S):
            ks = np.nonzero(cross[i])[0]
            if len(ks) == 0:
                continue
            k2 = (ks + 1) % M_GRID
            frac = g[i, ks] / (g[i, ks] - g[i, k2])
            tc = theta[ks] + frac * (2 * np.pi / M_GRID)
            ang = np.angle(z[i][right[i]]) % (2 * np.pi)
            if len(ang):
                dd = circ_dist(ang[:, None], tc[None, :]).min(axis=1) / unit
                dists.append(dd)
            ar = rng.uniform(0, 2 * np.pi, size=max(1, len(ang)))
            dists_rand.append(circ_dist(ar[:, None], tc[None, :]).min(axis=1) / unit)
        dd = np.concatenate(dists) if dists else np.zeros(0)
        dr = np.concatenate(dists_rand) if dists_rand else np.zeros(0)
        ncross = float(cross.sum() / S)
        out.update(p3_cross_per_period=ncross, p3_cross_per_zero=ncross / N,
                   p3_med=float(np.median(dd)) if len(dd) else None,
                   p3_gt_half=float((dd > 0.5).mean()) if len(dd) else None,
                   p3_rand_med=float(np.median(dr)) if len(dr) else None,
                   p3_rand_gt_half=float((dr > 0.5).mean()) if len(dr) else None,
                   p3_hist=np.histogram(dd, bins=np.arange(0, 2.0001, 0.1))[0].tolist())
    return out


def n_range(D):
    n0 = int(round(math.log(T_MIN ** 2 * abs(D) / (4 * math.pi ** 2))))
    n1 = int(round(math.log(T_MAX ** 2 * abs(D) / (4 * math.pi ** 2))))
    return list(range(max(n0, 4), n1 + 1))


def main():
    S = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != "test" else 10000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261015
    test = "test" in sys.argv
    global PODZIAL
    if "rowny" in sys.argv:
        PODZIAL = "rowny"
    rng = np.random.default_rng(seed)
    t0 = time.time()
    res = {"meta": dict(S=S, seed=seed, podzial=PODZIAL, numpy=np.__version__, python=sys.version.split()[0], TOL=TOL,
                        M_GRID=M_GRID, T_MIN=T_MIN, T_MAX=T_MAX, data="2026-10-15",
                        model="CUE real-form, components independent, weights 1 (real chars) / 2 (complex pairs)"),
           "cells": []}
    lines = ["# M1-RM: model macierzy losowych dla Z_Q (kod/m1_model.py), S=%d, seed=%d" % (S, seed),
             "# f_off = N_off/N_tot; y = (Re ρ − 1/2)·log(t√|D|/2π); d = Re ρ − 1/2; s = odstęp zer NA prostej / (2π/N);",
             "# r = <min/max> sąsiednich odstępów (GUE 0.5996, Poisson 0.3863); P3: odległość zera poza prostą od najbliższego",
             "# przecięcia |F1| = |F2| (w średnich odstępach 2π/N), mediana i P(>0.5); 'los' = to samo dla punktów losowych."]
    forms = [-4, -20] if test else FORMY
    for D in forms:
        h, pairs, npairs = structure(D)
        lines.append("")
        lines.append("## D = %d: h = %d, pary rodzajowe %s, pary zespolone %d" % (D, h, pairs, npairs))
        lines.append("N  t_equiv   f_off±se        y_q25 y_q50 y_q75 y_q90 y_max  P(d>.1) P(d>.25) P(d>.5)  s_mean s_var P(s<.5) r      P3med P3>.5 los_med los>.5  bad amb mism")
        Ns = [13] if test else n_range(D)
        for N in Ns:
            Sc = 1000 if test else S
            c = sample_cell(D, N, Sc, rng, want_p3=True)
            res["cells"].append(c)
            npairs_off = max(c["n_off_pairs"], 1)
            p3 = ("%5.2f %5.3f %5.2f %5.3f" % (c["p3_med"], c["p3_gt_half"], c["p3_rand_med"], c["p3_rand_gt_half"])
                  if c.get("p3_med") is not None else "   -     -     -     -  ")
            yq = c["y_q"] or [float("nan")] * 4
            lines.append("%2d %8.0f  %.4f±%.4f  %5.2f %5.2f %5.2f %5.2f %5.2f  %.4f  %.4f   %.4f  %.3f  %.3f %.4f  %.4f  %s  %d %d %d" % (
                N, c["t_equiv"], c["f_off"], c["f_se"], yq[0], yq[1], yq[2], yq[3], c["y_max"] or float("nan"),
                c["d_gt"][0] / npairs_off, c["d_gt"][1] / npairs_off, c["d_gt"][2] / npairs_off,
                c["s_mean"] or float("nan"), c["s_var"] or float("nan"), (c["s_lt"] or [0, 0])[1], c["r_mean"] or float("nan"),
                p3, c["bad"], c["ambiguous"], c["mismatch_signchanges"]))
            print(lines[-1], flush=True)
    dt = time.time() - t0
    lines.append("")
    lines.append("# czas: %.0f s" % dt)
    res["meta"]["czas_s"] = dt
    suffix = ("_test" if test else "") + ("_rowny" if PODZIAL == "rowny" else "")
    with open("out/m1_rm%s.txt" % suffix, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open("out/m1_rm%s.json" % suffix, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False)
    print("zapisano out/m1_rm%s.txt, czas %.0f s" % (suffix, dt))


if __name__ == "__main__":
    main()

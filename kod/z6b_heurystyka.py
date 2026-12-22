# -*- coding: utf-8 -*-
"""
Z6b (ULTRAPLAN 11.4 K8, 24.10.2026): heurystyka sztywności zer NA prostej (κ = r − r_RM) i niedoboru zer poza prostą
(Δ = f − f_RM) dla Z_Q formy głównej Q = (1, b, c') wyróżnika D < −4. SZKIC, bez sprawdzenia przez człowieka.

A. Szkielet (fakt strukturalny — sumowanie Poissona po x w wierszach y ≠ 0, tj. wzór Chowli–Selberga; wyprowadzenie
   w B §5, literatura z pamięci, SPRAWDZIĆ w Z1). Dla Λ_Q(s) = (√|D|/2π)^s Γ(s) Z_Q(s) (rzeczywista na prostej, Λ(s) = Λ(1−s)):
       Λ_Q(s) = T(s) + T(1 − s) + B(s),   T(s) = 2 (√|D|/2π)^s Γ(s) ζ(2s)   [wiersz y = 0: 2ζ(2s), i jego lustro],
       B(s) = 8√π (√|D|/2π)^{1/2} Σ_{m≥1} m^{s−1/2} σ_{1−2s}(m) ε_m K_{s−1/2}(π m √|D|)   [wiersze y ≠ 0; |ε_m| ≤ 1 fazy od b].
   Na prostej: Λ_Q(½+it) = 2|T| cos(θ_Q(t) + arg ζ(1+2it)) + B(½+it), θ_Q(t) = Im log Γ(½+it) + t log(√|D|/2π).
   Sam szkielet 2 Re T ma WSZYSTKIE zera na prostej, w punktach θ_Q(t) + arg ζ(1+2it) ≡ π/2 (mod π) (|ζ(1+2it)| ≠ 0), prawie
   regularnie (arg ζ(1+2it) ma wariancję O(1)). K_{it}(x) jest wykładniczo małe dla x > t, więc B jest zaniedbywalne dla
   t < t₁ := π√|D| i wyraz m „włącza się” przy t_m = m t₁ (punkt zwrotny, wzmocnienie Airy'ego o szerokości ~t^{1/3}).
   Dla t ≫ t₁: |B_m|/|T| ≈ 4√π |σ_{−2it}(m)| (t² − t_m²)^{−1/4} / |ζ(1+2it)|, więc stosunek mocy szum/sygnał
       ε_B²(t) = 4π Σ_{m: t_m < t} |σ_{−2it}(m)|² (t² − t_m²)^{−1/2} / |ζ(1+2it)|²  ≈  π ⟨d(m)⟩ / (√(|D|/4) ζ(2))
   (średnio po t: |σ|² → d(m), |ζ|² → ζ(2)); maleje jak 1/√|D| i rośnie POWOLI z t, bo ⟨d(m)⟩ ≈ ln(t/t₁) + 2γ, czyli
   ε_B² ≈ (12/(π√|D|))(ln(t/t₁) + 2γ) (korekta po recenzji 24.10 — pierwotnie błędnie „nie zależy od t”) — regularność zer
   rośnie z |D|, nie z h jako takim (dla jednej klasy na rodzaj h rośnie z |D|, stąd pozorne κ(h)), a efekt szkieletu zanika
   powoli z t. Tu: ε_B² z d(m), ζ(2) i
   ograniczeniem (t² − t_m²)^{−1/2} ≤ ½ t^{−2/3} (wartość w odległości 2t^{1/3} od punktu zwrotnego).
B. Wersja szeregu Dirichleta (pierwsza, gorsza): Z_Q^H ≈ 2Σ_{n≤X} r_Q(n) n^{−1/2} cos(θ_Q − t log n), X = t√|D|/2π;
   sygnał = n = 1 (wspólny dla h składowych), szum = reszta: ε²(Q,t) = Σ_{2≤n≤X} (r_Q(n)/w)²/n ≈ (3h/|D|)Π_{p|D} p/(p+1)
   (log²X + 2 log X) (ortogonalność charakterów rodzajów; w = 2). Rośnie jak log² t (ε_B² jak ln t — trend w t ich nie
   rozróżnia, recenzja 24.10); gładką część wierszy y ≠ 0 (lustro ζ(2s−1), część szkieletu) liczy jako szum. Zachowana do porównania.
C. M1-RM (kod/m1_model.py, CUE) ma spójny tylko współczynnik n = 1 (bez kwadratów n = m², bez struktury Bessela) i energię
   współczynników E|Sc_k|² = 1 (C_D ≡ 1), więc nie może dać f = 0.04, r = 0.64 dla −840 ani zmiany z |D|.
Modele numeryczne (wielomiany trygonometryczne stopnia N jak w kod/m1_model.py; zera poza osią w parach z, 1/z̄):
  M1-G   : 2cos(Nθ/2) + szum gaussowski o widmie trójkątnym (kształt iloczynu CUE i a(n)²/n ∝ log n), moc szumu/sygnału = ε².
  M1-RM-C: suma h składowych M1-RM, wnętrze × λ, λ² = 2h²ε²/Σ_j E_j (E_j = Π(n_i+1) − 2) — ciężkie ogony amplitud.
  Oba z parametrem ε² (szereg Dirichleta) albo ε_B² (Bessel); sygnał = czysty cosinus (r = 1), więc r modelu ≥ r szkieletu.
D. Test na danych (post hoc, pasmo (10², 10³], out/zq_cert_D*_T1000_zeros.csv): odległość zer Arb NA prostej od najbliższego
   zera szkieletu (w jednostkach lokalnego odstępu π/θ_Q'); r_skel; zera poza prostą a punkty zwrotne t_m (faza t/t₁ mod 1);
   korelacje Spearmana Δ, κ z log|D| i ε_B².
Użycie (z katalogu głównego, Windows): python kod/z6b_heurystyka.py [S=3000] [seed=20261024] [test]
Wyjście: out/z6b_heurystyka.txt, .json (UTF-8); siatka arg ζ(1+2it) w out/z6b_argzeta_100_1000.npz (Euler–Maclaurin, M = 4000,
błąd < 1e−8, sprawdzone z mpmath). Jeden wątek BLAS (limit 25 % CPU, polecenie Mateusza 20.10).
"""
import os, sys, json, math, time, re
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import scipy.special as sps
from scipy.stats import spearmanr
import m1_model as M
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

TEST = "test" in sys.argv
S = int([a for a in sys.argv[1:] if a.isdigit()][0]) if any(a.isdigit() for a in sys.argv[1:]) else (300 if TEST else 3000)
SEED = int([a.split("=")[1] for a in sys.argv[1:] if a.startswith("seed=")][0]) if any(a.startswith("seed=") for a in sys.argv[1:]) else 20261024
TRENING = [-20, -24, -84, -40, -52, -148, -120, -228, -840]          # zbiór eksploracyjny + potwierdzający (dane znane)
P9 = [-35, -51, -91, -115, -123, -132, -168, -195, -280, -420, -660, -5460]   # −35 odebrane 24.10, reszta PRZED danymi
PASMA = [(100.0, 1000.0), (1000.0, 10000.0)]
EPS_GRID = [0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 1e9]
ZETA2 = math.pi ** 2 / 6
rng = np.random.default_rng(SEED)
TOL = M.TOL


def forma_glowna(D):
    assert D < -4 and D % 4 in (0, 1)
    return (1, 0, -D // 4) if D % 4 == 0 else (1, 1, (1 - D) // 4)


def r_Q(D, Xmax):
    """r_Q(n) formy głównej dla n = 0..Xmax (liczba par (x,y) ∈ ℤ² z Q(x,y) = n), przez wyliczenie punktów siatki."""
    a, b, c = forma_glowna(D)
    Xmax = int(Xmax)
    r = np.zeros(Xmax + 1, dtype=np.int64)
    ymax = int(math.isqrt(4 * Xmax // (-D))) + 1
    for y in range(-ymax, ymax + 1):
        rest = Xmax - (-D) * y * y / 4.0
        if rest < 0:
            continue
        R = math.sqrt(rest)
        x0 = -b * y / 2.0
        xs = np.arange(math.floor(x0 - R) - 1, math.ceil(x0 + R) + 2, dtype=np.int64)
        n = a * xs * xs + b * xs * y + c * y * y
        n = n[(n <= Xmax) & (n >= 0)]
        r += np.bincount(n, minlength=Xmax + 1)
    assert r[0] == 1 and r[1] == 2, (D, r[:3])
    return r


def eps2_cum(D, Xmax):
    """Tablica E[X] = Σ_{2≤n≤X} (r_Q(n)/2)²/n dla X = 0..Xmax (ostre obcięcie)."""
    r = r_Q(D, Xmax)
    n = np.arange(Xmax + 1, dtype=float)
    term = np.zeros(Xmax + 1)
    term[2:] = (r[2:] / 2.0) ** 2 / n[2:]
    return np.cumsum(term)


def X_of_t(D, t):
    return t * math.sqrt(-D) / (2 * math.pi)


def primes_of(n):
    n = abs(n); ps = []; p = 2
    while p * p <= n:
        if n % p == 0:
            ps.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        ps.append(n)
    return ps


def C_D(D):
    h = M.structure(D)[0]
    P = 1.0
    for p in primes_of(D):
        P *= p / (p + 1.0)
    return 6.0 * h * h / abs(D) * P, h


def eps2_asympt(D, t):
    c, h = C_D(D)
    L = math.log(X_of_t(D, t))
    return c / (2.0 * h) * (L * L + 2 * L)


def ndiv(m):
    return sum(1 for d in range(1, int(math.isqrt(m)) + 1) if m % d == 0) * 2 - (1 if math.isqrt(m) ** 2 == m else 0)


def eps2_bessel(D, t):
    """ε_B²(t) = 4π Σ_{m: t_m < t} d(m) min((t² − t_m²)^{−1/2}, ½ t^{−2/3}) / ζ(2),  t_m = m·π√|D|  (0 dla t < t₁)."""
    t1 = math.pi * math.sqrt(-D)
    cap = 0.5 * t ** (-2.0 / 3.0)
    s = 0.0
    for m in range(1, int(t / t1) + 1):
        g = t * t - (m * t1) ** 2
        s += ndiv(m) * min(g ** -0.5 if g > 0 else cap, cap)
    return 4 * math.pi * s / ZETA2


def band_weights(D, a, b, Ns):
    """Wagi komórek N w paśmie (a, b]: gęstość zer ∝ L(t) = log(t√|D|/2π), siatka log-równomierna (dt ∝ t), interpolacja
    liniowa między całkowitymi N (jak kod/m1_rejestracja.py). Zwraca (ts, wt, W[N]) — W znormalizowane do 1."""
    ts = np.exp(np.linspace(math.log(a), math.log(b), 400))
    L = np.log(ts * math.sqrt(-D) / (2 * math.pi))
    wt = L * ts
    Nc = 2 * L
    W = {}
    for N in Ns:
        hat = np.maximum(0.0, 1.0 - np.abs(Nc - N))
        W[N] = float((wt * hat).sum())
    tot = sum(W.values()) or 1.0          # Ns = [0] (tylko siatka t i wagi) ⇒ brak komórek, bez dzielenia przez 0
    return ts, wt, {N: W[N] / tot for N in Ns}


def cells_for_band(D, a, b):
    La = math.log(X_of_t(D, a)); Lb = math.log(X_of_t(D, b))
    return list(range(int(math.floor(2 * La)), int(math.ceil(2 * Lb)) + 1))


def r_stat(t_sorted):
    """r = ⟨min(s_i, s_{i+1})/max(s_i, s_{i+1})⟩ dla kolejnych odstępów ciągu rosnącego (bez okresowości)."""
    g = np.diff(t_sorted)
    if len(g) < 2:
        return float("nan"), 0
    rr = np.minimum(g[:-1], g[1:]) / np.maximum(g[:-1], g[1:])
    return float(rr.mean()), int(len(rr))


def zero_stats(s, N):
    """Zera wielomianów s (S, N+1) (najwyższy stopień pierwszy): f, r, kontrola zmian znaku jak w kod/m1_model.py."""
    z = M.companion_roots(s)
    lz = np.log(np.abs(z))
    on = np.abs(lz) < TOL
    amb = int(((np.abs(lz) >= TOL * 0.1) & (np.abs(lz) < TOL * 10)).sum())
    n_on = on.sum(axis=1)
    right = lz > TOL
    n_off = 2 * right.sum(axis=1)
    bad = int((n_on + n_off != N).sum())
    theta = np.linspace(0, 2 * np.pi, M.M_GRID, endpoint=False)
    Zg = M.eval_on_grid(s, N, theta)
    sg = np.sign(Zg)
    sg_ext = np.concatenate([sg, ((-1) ** N) * sg[:, :1]], axis=1)
    sc = (sg_ext[:, 1:] != sg_ext[:, :-1]).sum(axis=1)
    mismatch = int((sc != n_on).sum())
    th_on = np.where(on, np.angle(z), np.nan)
    r_all, sp_all = [], []
    for i in range(s.shape[0]):
        t = np.sort(th_on[i][~np.isnan(th_on[i])])
        if len(t) < 2:
            continue
        gaps = np.diff(np.concatenate([t, [t[0] + 2 * np.pi]])) * N / (2 * np.pi)
        sp_all.append(gaps)
        g2 = np.concatenate([gaps, gaps[:1]])
        r_all.append(np.minimum(g2[:-1], g2[1:]) / np.maximum(g2[:-1], g2[1:]))
    rr = np.concatenate(r_all) if r_all else np.zeros(0)
    sp = np.concatenate(sp_all) if sp_all else np.zeros(0)
    Ssz = s.shape[0]
    return dict(f=float(n_off.sum() / (Ssz * N)), f_se=float(np.std(n_off / N) / math.sqrt(Ssz)),
                r=float(rr.mean()) if len(rr) else float("nan"),
                r_se=float(np.std([x.mean() for x in r_all]) / math.sqrt(len(r_all))) if len(r_all) > 1 else float("nan"),
                s_lt_half=float((sp < 0.5).mean()) if len(sp) else float("nan"),
                bad=bad, amb=amb, mismatch=mismatch, S=Ssz)


def model_gauss(N, eps2, S, rng, widmo="trojkat"):
    """M1-G: c_0 = c_N = 1 (składnik spójny 2cos(Nθ/2)), wnętrze gaussowskie z c_{N−k} = conj(c_k), E|c_k|² ∝ w_k,
    w_k = min(k, N−k) + 1 (trójkąt) albo 1 (płasko); moc szumu / moc sygnału = ε² (ε² ≥ 1e8 ⇒ bez składnika spójnego)."""
    k = np.arange(1, N)
    w = (np.minimum(k, N - k) + 1.0) if widmo == "trojkat" else np.ones(N - 1)
    c = np.zeros((S, N + 1), dtype=complex)
    g = (rng.standard_normal((S, N - 1)) + 1j * rng.standard_normal((S, N - 1))) / math.sqrt(2.0)
    g = g * np.sqrt(w)[None, :]
    half = (N - 1) // 2
    c[:, 1:1 + half] = g[:, :half]
    c[:, N - half:N] = np.conj(g[:, :half][:, ::-1])
    if N % 2 == 0:
        c[:, N // 2] = np.real(g[:, half]) * math.sqrt(2.0)
    noise_power = float(w.sum())          # E Σ_{k=1}^{N−1} |c_k|²
    if eps2 >= 1e8:        # bez składnika spójnego: wielomian stopnia N−2 z samego wnętrza (recenzja 24.10: c₀ = c_N = 1e−6 dawało 2 zera-artefakty)
        return zero_stats(c[:, 1:N].copy(), N - 2)
    else:
        lam = math.sqrt(2.0 * eps2 / noise_power)      # moc sygnału |c_0|² + |c_N|² = 2
        c[:, 0] = 1.0; c[:, N] = 1.0
    c[:, 1:N] *= lam
    return zero_stats(c, N)


def model_rmc(D, N, eps2, S, rng):
    """M1-RM-C: suma składowych M1-RM (rozmiary jak kod/m1_model.py), wnętrze każdej składowej × λ,
    λ² = 2h²ε² / Σ_j E_j; E_j = Π(n_i+1) − 2 (rzeczywista) albo 4(N+1−2) (zespolona, waga 2). ε² = None ⇒ λ = 1 (M1-RM)."""
    h, pairs, npairs = M.structure(D)
    comps = []
    for (d1, d2) in pairs:
        n1 = int(round(N / 2 + 0.5 * math.log(abs(d1) / abs(d2))))
        n1 = min(max(n1, 1), N - 1)
        comps.append(((n1, N - n1), 1.0))
    for _ in range(npairs):
        comps.append(((N,), 2.0))
    E = sum(wgt * wgt * (np.prod([n + 1 for n in sz]) - 2) for sz, wgt in comps)
    lam = 1.0 if eps2 is None else math.sqrt(2.0 * h * h * eps2 / E)
    s = None
    for sz, wgt in comps:
        c = M.real_form_component(S, sz, N, rng) * wgt
        c[:, 1:N] *= lam
        s = c if s is None else s + c
    out = zero_stats(s, N)
    out.update(lam=lam, eps2_rm=float(E / (2.0 * h * h)), h=h, sizes=[list(sz) for sz, _ in comps])
    return out


def dane_z2(D):
    """f, r z out/z2_test_D<D>_T1000.txt (pasmo (10², 10³]) — jeśli plik istnieje."""
    fn = "out/z2_test_D%d_T1000.txt" % D
    if not os.path.exists(fn):
        return None
    txt = open(fn, encoding="utf-8").read()
    m1 = re.search(r"P1b: n_tot = (\d+), n_off = (\d+), f = ([\d.]+) ± ([\d.]+), f_RM = ([\d.]+)", txt)
    m4 = re.search(r"P4: r = ([\d.]+) ± ([\d.]+) vs r_RM = ([\d.]+)", txt)
    if not (m1 and m4):
        return None
    return dict(n_tot=int(m1.group(1)), n_off=int(m1.group(2)), f=float(m1.group(3)), f_se=float(m1.group(4)), f_RM=float(m1.group(5)),
                r=float(m4.group(1)), r_se=float(m4.group(2)), r_RM=float(m4.group(3)))


def zera_arb(D, a, b):
    """Zera Arb z out/zq_cert_D<D>_T1000_zeros.csv w paśmie (a, b]: t zer na prostej; (re, t) zer poza prostą z re > 1/2."""
    fn = "out/zq_cert_D%d_T1000_zeros.csv" % D
    if not os.path.exists(fn):
        return None
    on, off = [], []
    for line in open(fn, encoding="utf-8"):
        p = line.strip().split(",")
        if len(p) < 3 or p[0] == "typ":
            continue
        re_, t = float(p[1]), float(p[2])
        if not (a < t <= b):
            continue
        if p[0] == "on":
            on.append(t)
        elif re_ > 0.5:
            off.append((re_, t))
    return np.array(sorted(on)), np.array(off)


def argzeta_grid(a, b, step=0.02, Mem=4000):
    """arg ζ(1+2it) i |ζ(1+2it)| na siatce t ∈ [a, b] (Euler–Maclaurin z 4 poprawkami, M = 4000; błąd < 1e−8 dla 2t ≤ 4000)."""
    fn = "out/z6b_argzeta_%g_%g.npz" % (a, b)
    if os.path.exists(fn):
        d = np.load(fn)
        if abs(d["t"][1] - d["t"][0] - step) < 1e-12:
            return d["t"], d["arg"], d["absz"]
    t = np.arange(a, b + step / 2, step)
    Z = np.zeros(len(t), dtype=complex)
    n = np.arange(1, Mem, dtype=float)
    logn = np.log(n)
    for i0 in range(0, len(t), 500):
        u = 2 * t[i0:i0 + 500]
        s = 1 + 1j * u
        S = (np.exp(-1j * np.outer(u, logn)) / n[None, :]).sum(axis=1)
        S += Mem ** (1 - s) / (s - 1) + 0.5 * Mem ** (-s) + s * Mem ** (-s - 1) / 12 - s * (s + 1) * (s + 2) * Mem ** (-s - 3) / 720
        Z[i0:i0 + 500] = S
    arg = np.angle(Z)
    np.savez(fn, t=t, arg=arg, absz=np.abs(Z))
    return t, arg, np.abs(Z)


def theta_Q(D, t):
    return np.imag(sps.loggamma(0.5 + 1j * t)) + t * math.log(math.sqrt(-D) / (2 * math.pi))


def dtheta_Q(D, t):
    return np.real(sps.digamma(0.5 + 1j * t)) + math.log(math.sqrt(-D) / (2 * math.pi))


def szkielet(D, tg, argz):
    """Zera szkieletu: θ_Q(t) + arg ζ(1+2it) = π/2 + kπ (interpolacja liniowa na siatce; g prawie monotoniczne)."""
    g = theta_Q(D, tg) + argz
    nonmono = int((np.diff(g) <= 0).sum())
    gm = np.maximum.accumulate(g)
    k0 = math.ceil((gm[0] - math.pi / 2) / math.pi); k1 = math.floor((gm[-1] - math.pi / 2) / math.pi)
    targets = math.pi / 2 + math.pi * np.arange(k0, k1 + 1)
    tz = np.interp(targets, gm, tg)
    return tz, nonmono


def szkielet_vs_dane(D, tg, argz, a, b):
    """Statystyki §4 dla jednej formy: zera szkieletu w (a, b], r_skel, porównanie z zerami Arb (jeśli są)."""
    tz, nonmono = szkielet(D, tg, argz)
    rs, _ = r_stat(tz)
    rec = dict(n_skel=int(len(tz)), r_skel=rs, nonmono=nonmono)
    z = zera_arb(D, a, b)
    if z is None:
        return rec, "   —     — | %6.3f    —    | (brak danych)" % rs
    on, off = z
    idx = np.searchsorted(tz, on)
    lo = tz[np.clip(idx - 1, 0, len(tz) - 1)]; hi = tz[np.clip(idx, 0, len(tz) - 1)]
    dmin = np.minimum(np.abs(on - lo), np.abs(on - hi)) * dtheta_Q(D, on) / math.pi
    r_d, _ = r_stat(on)
    t1 = math.pi * math.sqrt(-D)
    if len(off):
        toff = off[:, 1]
        phi = (toff / t1) % 1.0
        zc = float(np.cos(2 * np.pi * phi).mean() * math.sqrt(2 * len(toff)))
        dist = np.minimum(phi, 1 - phi) * t1
        airy = float((dist < toff ** (1.0 / 3)).mean()); ocz = float((2 * toff ** (1.0 / 3) / t1).mean())
    else:
        zc = airy = ocz = float("nan")
    rec.update(n_on=int(len(on)), n_off_pairs=int(len(off)), r_dane=r_d, d_med=float(np.median(dmin)), d_q90=float(np.quantile(dmin, 0.9)),
               d_lt01=float((dmin < 0.1).mean()), d_lt025=float((dmin < 0.25).mean()), z_cos=zc, airy=airy, airy_ocz=ocz,
               d_hist=np.histogram(dmin, bins=np.arange(0, 0.5001, 0.05))[0].tolist(), d_over_half=int((dmin > 0.5).sum()))
    # pierwsze zero poza prostą a pierwszy punkt zwrotny t₁ (pełna lista zer, t > 0): heurystyka ⇒ n_< = 0, t_off,1 ∈ t₁ ± 2t₁^{1/3}
    okno = 2 * t1 ** (1.0 / 3)
    zall = zera_arb(D, 0.0, b)
    on_all, off_all = zall
    rec.update(t1=t1, okno=okno, n_on_below_t1=int((on_all < t1 - okno).sum()))
    if len(off_all):
        toff_all = np.sort(off_all[:, 1])
        rec.update(n_off_below_t1=int((toff_all < t1 - okno).sum()), t_off_1=float(toff_all[0]))
        txt_t1 = "%6.1f %6.1f %3d (%3d)" % (t1, toff_all[0], rec["n_off_below_t1"], rec["n_on_below_t1"])
    else:
        rec.update(n_off_below_t1=0, t_off_1=float("nan"))
        txt_t1 = "%6.1f    —     0 (%3d)" % (t1, rec["n_on_below_t1"])
    txt = "%4d %5d | %6.3f  %6.4f | %6.3f %6.3f %5.2f %5.2f | %4d %+6.2f %6.2f %5.2f | %s" % (
        len(on), 2 * len(off), rs, r_d, rec["d_med"], rec["d_q90"], rec["d_lt01"], rec["d_lt025"], len(off), zc, airy, ocz, txt_t1)
    return rec, txt


NAGLOWEK4 = "D      h  n_skel n_on n_off | r_skel  r_dane  | d: med   q90   P<.1  P<.25 | poza: n   z_cos  udz_Airy ocz. | t₁  t_off,1 n_<(on_<) | nonmono"


def tryb_szkielet(Ds):
    """python kod/z6b_heurystyka.py szkielet D1 D2 ... — tylko §4 dla podanych form (odbiór P9: K3/K4/K7); dopisuje do out/z6b_szkielet.txt."""
    a, b = PASMA[0]
    tg, argz, absz = argzeta_grid(a, b)
    out = ["# %s kod/z6b_heurystyka.py szkielet (pasmo (%g, %g]); %s" % (time.strftime("%Y-%m-%d %H:%M"), a, b, NAGLOWEK4)]
    for D in Ds:
        rec, txt = szkielet_vs_dane(D, tg, argz, a, b)
        out.append("%-6d %2d  %6d %s | %d" % (D, M.structure(D)[0], rec["n_skel"], txt, rec["nonmono"]))
    print("\n".join(out))
    open("out/z6b_szkielet.txt", "a", encoding="utf-8").write("\n".join(out) + "\n")


def main():
    t0 = time.time()
    lines = ["# Z6b — heurystyka κ(h): szkielet Chowli–Selberga i szum; kod/z6b_heurystyka.py, S=%d, seed=%d, %s" % (S, SEED, time.strftime("%Y-%m-%d %H:%M")),
             "# numpy %s, python %s; TOL=%g; ostre obcięcie X = t√|D|/2π; wagi pasma ∝ gęstość zer (jak kod/m1_rejestracja.py)" % (np.__version__, sys.version.split()[0], TOL),
             "# ε² = Σ_{2≤n≤X} (r_Q(n)/2)²/n (szereg Dirichleta, forma główna, wyliczenie dokładne); asym = (3h/|D|)Π_{p|D} p/(p+1)(log²X + 2log X)",
             "# ε_B² = 4π Σ_{m: m t₁ < t} d(m) min((t² − m²t₁²)^{−1/2}, ½t^{−2/3}) / ζ(2), t₁ = π√|D| (obraz Bessela; 0 dla t < t₁)"]
    res = {"meta": dict(S=S, seed=SEED, numpy=np.__version__, python=sys.version.split()[0], TOL=TOL, data=time.strftime("%Y-%m-%d %H:%M"),
                        eps_grid=EPS_GRID, pasma=PASMA, trening=TRENING, P9=P9), "eps2": {}, "krzywe": {}, "formy": {}, "szkielet": {}, "korelacje": {}}
    formy = TRENING + P9
    # 1. ε² (Dirichlet) i ε_B² (Bessel): punktowo i po pasmach
    lines += ["", "## 1. Stosunek mocy szum/sygnał: ε² (szereg Dirichleta) i ε_B² (Bessel); t₁ = π√|D| (pierwszy punkt zwrotny)",
              "D      h  forma        C_D    t₁    | ε²(316) ε²(3162) pasmo1  asym1  pasmo2  asym2 | ε_B²(316) ε_B²(3162) pasmo1 pasmo2"]
    cum = {}; epsB_band = {}
    for D in formy:
        Xmax = int(X_of_t(D, 10000.0)) + 2
        cum[D] = eps2_cum(D, Xmax)
        c, h = C_D(D)
        t1 = math.pi * math.sqrt(-D)
        pts = [float(cum[D][int(X_of_t(D, t))]) for t in (316.2, 3162.3)]
        ptsB = [eps2_bessel(D, t) for t in (316.2, 3162.3)]
        bands = []; bandsB = []
        for (a, b) in PASMA:
            ts, wt, _ = band_weights(D, a, b, [0])
            e = np.array([cum[D][int(X_of_t(D, t))] for t in ts])
            ea = np.array([eps2_asympt(D, t) for t in ts])
            eb = np.array([eps2_bessel(D, t) for t in ts])
            bands.append((float((wt * e).sum() / wt.sum()), float((wt * ea).sum() / wt.sum())))
            bandsB.append(float((wt * eb).sum() / wt.sum()))
        epsB_band[D] = bandsB
        res["eps2"][str(D)] = dict(h=h, forma=forma_glowna(D), C_D=c, t1=t1, eps2_316=pts[0], eps2_3162=pts[1], epsB_316=ptsB[0], epsB_3162=ptsB[1],
                                   pasma=[dict(a=a, b=b, eps2=e, asym=ea, epsB=eb) for (a, b), (e, ea), eb in zip(PASMA, bands, bandsB)])
        lines.append("%-6d %2d  %-12s %5.3f %6.1f | %7.2f %8.2f %7.2f %6.2f %7.2f %6.2f | %8.2f %9.2f %7.2f %6.2f" % (
            D, h, str(forma_glowna(D)), c, t1, pts[0], pts[1], bands[0][0], bands[0][1], bands[1][0], bands[1][1], ptsB[0], ptsB[1], bandsB[0], bandsB[1]))
    print("\n".join(lines), flush=True)
    # 2. krzywe f(ε²), r(ε²): M1-G (N = 16) i M1-RM-C dla h = 2, 4, 8, 16 (N = 16)
    N0 = 16
    lines += ["", "## 2. Krzywe modelu przy N = %d: f i r jako funkcje ε² (ε² = ∞ ⇒ bez składnika spójnego)" % N0,
              "ε²      | M1-G trójkąt f      r      | M1-G płasko f      r      | RM-C h=2 (−20) f  r     | h=4 (−84) f   r     | h=8 (−840) f  r     | h=16 (−5460) f r"]
    for e in EPS_GRID:
        row = {"eps2": e}
        g1 = model_gauss(N0, e, S, rng, "trojkat"); g2 = model_gauss(N0, e, S, rng, "plasko")
        row["G_trojkat"] = g1; row["G_plasko"] = g2
        cells = []
        for D in (-20, -84, -840, -5460):
            rc = model_rmc(D, N0, None if e >= 1e8 else e, max(S // 2, 100), rng)
            row["RMC_%d" % D] = rc
            cells.append(rc)
        res["krzywe"][str(e)] = row
        lines.append("%-7s | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f   [bad %d amb %d mism %d]" % (
            ("∞" if e >= 1e8 else "%g" % e), g1["f"], g1["r"], g2["f"], g2["r"], cells[0]["f"], cells[0]["r"], cells[1]["f"], cells[1]["r"],
            cells[2]["f"], cells[2]["r"], cells[3]["f"], cells[3]["r"], g1["bad"] + sum(c["bad"] for c in cells), g1["amb"], g1["mismatch"]))
        print(lines[-1], flush=True)
    lines.append("# M1-RM (λ = 1) dla porównania: ε²_RM przy N = %d: %s" % (N0, ", ".join("%d: %.2f" % (D, res["krzywe"]["0.1"]["RMC_%d" % D]["eps2_rm"]) for D in (-20, -84, -840, -5460))))
    # 3. przewidywania po formach i pasmach
    lines += ["", "## 3. Formy: przewidywania f, r — M1-RM-C(h, ·) i M1-G(·) z ε² (Dirichlet) i z ε_B² (Bessel) wobec M1-RM i danych (dane: kod/z2_test_u.py, pasmo (10², 10³])",
              "D      h  pasmo        ε²    ε_B²  | RMC(ε²) f  r    | G(ε²) f   r    | RMC(ε_B²) f r   | G(ε_B²) f  r    | M1-RM f  r     | dane f±se   r±se        Δ      κ"]
    for D in formy:
        res["formy"][str(D)] = {}
        for (a, b) in PASMA:
            Ns = cells_for_band(D, a, b)
            ts, wt, W = band_weights(D, a, b, Ns)
            Nc = 2 * np.log(ts * math.sqrt(-D) / (2 * math.pi))
            e_t = np.array([cum[D][int(X_of_t(D, t))] for t in ts])
            eB_t = np.array([eps2_bessel(D, t) for t in ts])
            agg = {k: [0.0, 0.0] for k in ("RMC", "G", "RMCB", "GB", "RM")}
            eps_m = eB_m = 0.0; komorki = []
            for N in Ns:
                hat = np.maximum(0.0, 1.0 - np.abs(Nc - N)) * wt
                if hat.sum() <= 0:
                    continue
                eN = float((hat * e_t).sum() / hat.sum()); eBN = float((hat * eB_t).sum() / hat.sum())
                Sc = max(int(S * 0.6), 100)
                outs = dict(RMC=model_rmc(D, N, eN, Sc, rng), G=model_gauss(N, eN, Sc, rng, "trojkat"),
                            RMCB=model_rmc(D, N, max(eBN, 1e-3), Sc, rng), GB=model_gauss(N, max(eBN, 1e-3), Sc, rng, "trojkat"),
                            RM=model_rmc(D, N, None, Sc, rng))
                for key, o in outs.items():
                    agg[key][0] += W[N] * o["f"]; agg[key][1] += W[N] * o["r"]
                eps_m += W[N] * eN; eB_m += W[N] * eBN
                komorki.append(dict(N=N, w=W[N], eps2=eN, epsB=eBN, **outs))
            d = dane_z2(D) if (a, b) == PASMA[0] else None
            rec = dict(a=a, b=b, eps2=eps_m, epsB=eB_m, dane=d, komorki=komorki, **{k: dict(f=v[0], r=v[1]) for k, v in agg.items()})
            res["formy"][str(D)]["%g_%g" % (a, b)] = rec
            dtxt = ("%.3f±%.3f %.4f±%.4f %+.3f %+.3f" % (d["f"], d["f_se"], d["r"], d["r_se"], d["f"] - d["f_RM"], d["r"] - d["r_RM"])) if d else "—"
            lines.append("%-6d %2d  (%g,%g] %6.2f %5.2f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %6.3f %6.3f | %s" % (
                D, M.structure(D)[0], a, b, eps_m, eB_m, agg["RMC"][0], agg["RMC"][1], agg["G"][0], agg["G"][1], agg["RMCB"][0], agg["RMCB"][1],
                agg["GB"][0], agg["GB"][1], agg["RM"][0], agg["RM"][1], dtxt))
            print(lines[-1], flush=True)
    # 4. szkielet a dane Arb (pasmo (10², 10³])
    a, b = PASMA[0]
    tg, argz, absz = argzeta_grid(a, b)
    lines += ["", "## 4. Szkielet θ_Q + arg ζ(1+2it) ≡ π/2 (mod π) a zera Arb w (10², 10³] (d = odległość zera NA prostej od najbliższego zera szkieletu",
              "##    w jednostkach lokalnego odstępu π/θ_Q'; ciąg niezależny: mediana 0.25, P(d<0.1) = 0.20, P(d<0.25) = 0.50); zera poza prostą: faza φ = t/t₁ mod 1,",
              "##    z = ⟨cos 2πφ⟩√(2n) (skupienie przy punktach zwrotnych ⇒ z > 0), udział |t − m t₁| < t^{1/3} wobec oczekiwanego 2t^{1/3}/t₁; siatka arg ζ: max|arg| = %.2f, min|ζ| = %.3f" % (np.abs(argz).max(), absz.min()),
              NAGLOWEK4]
    for D in formy:
        rec, txt = szkielet_vs_dane(D, tg, argz, a, b)
        res["szkielet"][str(D)] = rec
        lines.append("%-6d %2d  %6d %s | %d" % (D, M.structure(D)[0], rec["n_skel"], txt, rec["nonmono"]))
        print(lines[-1], flush=True)
    # 5. korelacje post hoc (formy z danymi)
    Ds = [D for D in formy if dane_z2(D)]
    dd = [dane_z2(D) for D in Ds]
    Delta = np.array([d["f"] - d["f_RM"] for d in dd]); kappa = np.array([d["r"] - d["r_RM"] for d in dd])
    logD = np.log([-D for D in Ds]); eB = np.array([epsB_band[D][0] for D in Ds]); eD = np.array([res["formy"][str(D)]["100_1000"]["eps2"] for D in Ds])
    fdat = np.array([d["f"] for d in dd]); rdat = np.array([d["r"] for d in dd])
    lines += ["", "## 5. Korelacje Spearmana (post hoc, %d form z danymi: %s)" % (len(Ds), " ".join(str(D) for D in Ds))]
    for nm, x in (("log|D|", logD), ("ε_B²", eB), ("ε²", eD)):
        for ny, y in (("Δ = f − f_RM", Delta), ("κ = r − r_RM", kappa), ("f", fdat), ("r", rdat)):
            rho, p = spearmanr(x, y)
            res["korelacje"]["%s~%s" % (ny, nm)] = dict(rho=float(rho), p=float(p))
            lines.append("  %-13s ~ %-6s: ρ = %+.3f (p = %.3g)" % (ny, nm, rho, p))
    lines += ["", "# czas %.0f s" % (time.time() - t0)]
    res["meta"]["czas_s"] = time.time() - t0
    os.makedirs("out", exist_ok=True)
    suf = "_test" if TEST else ""
    open("out/z6b_heurystyka%s.txt" % suf, "w", encoding="utf-8").write("\n".join(lines) + "\n")
    json.dump(res, open("out/z6b_heurystyka%s.json" % suf, "w", encoding="utf-8"), indent=0, default=float)
    print("\n".join(lines[-(4 * 3 + 3):]))
    print("# zapisano out/z6b_heurystyka%s.txt/.json, czas %.0f s" % (suf, time.time() - t0))


if __name__ == "__main__":
    if "szkielet" in sys.argv:
        tryb_szkielet([int(x) for x in sys.argv[1:] if x.startswith("-") and x[1:].isdigit()])
    else:
        main()

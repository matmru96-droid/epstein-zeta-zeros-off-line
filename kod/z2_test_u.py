# -*- coding: utf-8 -*-
"""
Testy U zarejestrowane w B §3 (Z2, 15.10.2026) dla jednej formy: dane certyfikowane (out/zq_cert_D<D>_T<T>_zeros.csv)
wobec modelu M1-RM (out/m1_rm.json) i M1-BJ (out/m1_jensen.json), w paśmie Im ρ ∈ (a, b].
  P1a: liczba zer z Re ρ > σ1 wobec c⁺(σ1)·(b − a); z = (n − oczek.)/√(oczek. + se²).
  P1b: Δ = f_dane − f_RM (f_RM ważone gęstością zer po t), σ_dane = 2√n_par/n_tot; trend Δ po blokach (OLS, nachylenie/σ).
  P2: y = (Re ρ − ½)·L_t wobec dystrybuanty modelu (histogramy komórek N ważone oczekiwaną liczbą par): KS, p (scipy).
  P4: r = ⟨min/max⟩ odstępów zer na prostej wobec r_RM; P(s < ½).
Wynik: out/z2_test_D<D>_T<T>.txt. Werdykt „poza 3σ” dotyczy JEDNEJ formy; U z B §3 wymaga zgodności na ≥ 3 formach.
Użycie: python kod/z2_test_u.py D T [a=100] [b=T] [blok=100] [m1=out/m1_rm_P9.json]
"""
import sys, json, math
import numpy as np
from scipy import stats
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

opts = dict(x.split("=", 1) for x in sys.argv[1:] if "=" in x)   # m1=out/m1_rm_P9.json: komorki M1-RM innej probki (P9, 20.10 V)
argv = [x for x in sys.argv if "=" not in x]
D = int(argv[1]); T = int(argv[2])
a = float(argv[3]) if len(argv) > 3 else 100.0
b = float(argv[4]) if len(argv) > 4 else float(T)
blok = float(argv[5]) if len(argv) > 5 else 100.0
M1_PLIK = opts.get("m1", "out/m1_rm.json")
L = lambda t: np.log(t * math.sqrt(-D) / (2 * math.pi))
cells = {(c["D"], c["N"]): c for c in json.load(open(M1_PLIK, encoding="utf-8"))["cells"]}
bj = json.load(open("out/m1_jensen.json", encoding="utf-8"))
bins_y = np.arange(0, 4.0001, 0.1)
rows = [l.strip().split(",") for l in open("out/zq_cert_D%d_T%d_zeros.csv" % (D, T), encoding="utf-8")][1:]
typ = np.array([r[0] for r in rows]); re = np.array([float(r[1]) for r in rows]); im = np.array([float(r[2]) for r in rows])
on = typ == "on"
Ns = sorted(N for (d, N) in cells if d == D)


def model_band(lo, hi):
    ts = np.exp(np.linspace(math.log(lo), math.log(hi), 300))
    Ls = L(ts); dens = Ls / math.pi * np.gradient(ts); Nt = np.clip(2 * Ls, Ns[0], Ns[-1])
    g = lambda key, idx=None: np.interp(Nt, Ns, [cells[(D, N)][key] if idx is None else cells[(D, N)][key][idx] for N in Ns])
    f = g("f_off")
    out = dict(f=float((f * dens).sum() / dens.sum()), r=float((g("r_mean") * dens).sum() / dens.sum()),
               s_lt5=float((g("s_lt", 1) * dens).sum() / dens.sum()))
    H = np.zeros(len(bins_y) - 1); W = 0.0; over = 0.0
    for N in Ns:
        c = cells[(D, N)]; w = float((dens * f / 2 * (np.round(Nt) == N)).sum())
        if c["n_off_pairs"] > 0 and w > 0:
            H += w * np.array(c["y_hist"], float) / c["n_off_pairs"]; over += w * c["y_over4"] / c["n_off_pairs"]; W += w
    cdf = np.concatenate([[0], np.cumsum(H) / W]) if W > 0 else None
    out["cdf"] = (lambda y: np.interp(y, bins_y, cdf, right=cdf[-1])) if cdf is not None else None
    out["y_med"] = float(np.interp(0.5, cdf, bins_y)) if cdf is not None else float("nan")
    return out


def dane_band(lo, hi):
    sel = (im > lo) & (im <= hi)
    n_tot = int(sel.sum()); n_off = int((sel & ~on).sum()); npar = n_off // 2
    right = sel & (re > 0.5 + 1e-9); y = (re[right] - 0.5) * L(im[right])
    t_on = np.sort(im[sel & on]); gaps = np.diff(t_on) * L(t_on[:-1]) / math.pi
    r = np.minimum(gaps[:-1], gaps[1:]) / np.maximum(gaps[:-1], gaps[1:]) if len(gaps) > 2 else np.zeros(0)
    return dict(n_tot=n_tot, n_off=n_off, f=n_off / n_tot if n_tot else float("nan"),
                se=2 * math.sqrt(max(npar, 1)) / n_tot if n_tot else float("nan"), y=y, gaps=gaps, r=r,
                strips={s: int((sel & (re > s)).sum()) for s in (0.6, 0.7, 0.8, 0.9, 1.0)})


out = ["# Testy U (B §3, Z2) — D = %d, T = %d, pasmo (%g, %g], bloki %g; dane out/zq_cert_D%d_T%d_zeros.csv (konwencja ULTRAPLAN §9.2); M1-RM: %s" % (D, T, a, b, blok, D, T, M1_PLIK)]
dd = dane_band(a, b); mm = model_band(a, b)
# P1a
if str(D) in bj:
    sg = bj["meta"]["sigmas"]; cp = bj[str(D)]["cplus"]; cse = bj[str(D)]["cplus_se"]
    p1a = []
    for s1 in (0.6, 0.7, 0.8, 0.9, 1.0):
        k = min(range(len(sg)), key=lambda i: abs(sg[i] - s1))
        exp_ = max(cp[k], 0.0) * (b - a); se_ = cse[k] * (b - a); n = dd["strips"][s1]
        z = (n - exp_) / math.sqrt(max(exp_, 0.5) + se_ ** 2)
        p1a.append("Re>%.1f: %d vs %.1f±%.1f (z = %+.1f)" % (s1, n, exp_, se_, z))
    out.append("P1a (M1-BJ): " + "; ".join(p1a))
else:
    out.append("P1a (M1-BJ): brak modelu M1-BJ dla tej formy (probka P9, 20.10 V) — pominiete; zera z Re>0.6..1.0: %s" % dd["strips"])
# P1b
delta = dd["f"] - mm["f"]; z = delta / dd["se"]
out.append("P1b: n_tot = %d, n_off = %d, f = %.4f ± %.4f, f_RM = %.4f, Δ = %+.4f (z = %+.2f) %s" % (
    dd["n_tot"], dd["n_off"], dd["f"], dd["se"], mm["f"], delta, z, "POZA 3σ" if abs(z) > 3 else "w 3σ"))
edges = np.arange(a, b + 1e-9, blok)
bl = []
for lo, hi in zip(edges[:-1], edges[1:]):
    d_ = dane_band(lo, hi)
    if d_["n_tot"] >= 20:
        m_ = model_band(lo, hi); bl.append(((lo + hi) / 2, d_["f"] - m_["f"], d_["se"]))
if len(bl) >= 4:
    x = np.array([q[0] for q in bl]); yv = np.array([q[1] for q in bl]); w = 1 / np.array([q[2] for q in bl]) ** 2
    X = np.vstack([np.ones_like(x), x]).T; Wm = np.diag(w)
    beta = np.linalg.solve(X.T @ Wm @ X, X.T @ Wm @ yv); cov = np.linalg.inv(X.T @ Wm @ X)
    out.append("P1b trend: Δ po %d blokach: nachylenie %.2e ± %.2e na jednostkę t (z = %+.2f); Δ w blokach: %s" % (
        len(bl), beta[1], math.sqrt(cov[1, 1]), beta[1] / math.sqrt(cov[1, 1]), " ".join("%+.3f" % q[1] for q in bl)))
# P2
y = dd["y"]
if len(y) >= 10 and mm["cdf"] is not None:
    ks = stats.kstest(y, mm["cdf"])
    out.append("P2: n = %d, mediana y dane %.3f vs model %.3f (%s), KS D = %.3f, p = %.2e %s" % (
        len(y), np.median(y), mm["y_med"], "w prawo" if np.median(y) > mm["y_med"] else "w lewo", ks.statistic, ks.pvalue,
        "ISTOTNE (p < 1e-3)" if ks.pvalue < 1e-3 else "nieistotne"))
# P4
if len(dd["r"]) > 10:
    r = dd["r"]; sr = r.std() / math.sqrt(len(r)); zr = (r.mean() - mm["r"]) / sr
    out.append("P4: r = %.4f ± %.4f vs r_RM = %.4f (z = %+.2f) %s; P(s<½) = %.4f vs %.4f; E s = %.3f (1/(1−f) = %.3f)" % (
        r.mean(), sr, mm["r"], zr, "POZA 3σ" if abs(zr) > 3 else "w 3σ", (dd["gaps"] < 0.5).mean(), mm["s_lt5"], dd["gaps"].mean(), 1 / (1 - dd["f"])))
txt = "\n".join(out) + "\n"
print(txt)
open("out/z2_test_D%d_T%d.txt" % (D, T), "w", encoding="utf-8").write(txt)

# -*- coding: utf-8 -*-
"""
Statystyki P1–P4 z certyfikowanych list zer (out/zq_cert_D<D>_T<T>_zeros.csv) w konwencji modelu M1
i porównanie z out/m1_rm.json (M1-RM) oraz out/m1_jensen.json (M1-BJ), jeśli istnieją.

Komórki w t: N = round(log(t²|D|/4π²)) (lokalna liczba zer na okres 2π modelu), t ∈ (t_{N−1/2}, t_{N+1/2}],
t_x = 2π e^{x/2}/√|D|. W każdej komórce: n_tot, n_off (zera, nie pary), f = n_off/n_tot ± 2√(n_par)/n_tot,
y = (Re ρ − 1/2)·log(Im ρ √|D|/2π) dla Re ρ > 1/2 (kwartyle), liczba zer z Re ρ > σ1 na jednostkę t,
odstępy zer NA prostej s = Δt·L_t/π (L_t = log(t√|D|/2π); średnia 1/(1−f)), r = <min/max sąsiednich odstępów>.
Konwencja zliczania: zera z 0.05 < Im ρ ≤ T, para (ρ, 1−ρ̄) = dwa zera, zera z Re ρ > 1 lub < 0 wliczone.
Użycie: python kod/m1_porownaj.py D T [tmin=100]
Wyjście: out/m1_porownanie_D<D>_T<T>.txt (UTF-8).
"""
import sys, json, math, os
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

D = int(sys.argv[1]); T = float(sys.argv[2]); TMIN = float(sys.argv[3]) if len(sys.argv) > 3 else 100.0
SIG = [0.6, 0.7, 0.8, 0.9, 1.0]
rows = [l.strip().split(",") for l in open("out/zq_cert_D%d_T%d_zeros.csv" % (D, int(T)), encoding="utf-8")][1:]
typ = np.array([r[0] for r in rows]); re = np.array([float(r[1]) for r in rows]); im = np.array([float(r[2]) for r in rows])
on = typ == "on"
L = lambda t: np.log(t * math.sqrt(-D) / (2 * math.pi))
tN = lambda x: 2 * math.pi * math.exp(x / 2) / math.sqrt(-D)
model = {}
if os.path.exists("out/m1_rm.json"):
    for c in json.load(open("out/m1_rm.json", encoding="utf-8"))["cells"]:
        model[(c["D"], c["N"])] = c
bj = None
if os.path.exists("out/m1_jensen.json"):
    j = json.load(open("out/m1_jensen.json", encoding="utf-8"))
    if str(D) in j:
        bj = j[str(D)]; bjs = j["meta"]["sigmas"]
out = ["# D = %d, T = %.0f, zera z Im ρ ∈ (%.0f, %.0f]; dane: out/zq_cert_D%d_T%d_zeros.csv; model: out/m1_rm.json%s" % (
    D, T, TMIN, T, D, int(T), " (brak)" if not model else ""),
    "# kolumny: N, przedział t, n_tot, n_off, f_dane ± se | f_model ± se | y_q25/q50/q75 dane | model | s_mean, r dane | model"]
Nmin = int(round(2 * L(TMIN))); Nmax = int(round(2 * L(T)))
tot_pred, tot_n = 0.0, 0
for N in range(Nmin, Nmax + 1):
    lo, hi = max(tN(N - 0.5), TMIN), min(tN(N + 0.5), T)
    if hi <= lo:
        continue
    sel = (im > lo) & (im <= hi)
    n_tot = int(sel.sum()); n_off = int((sel & ~on).sum()); npar = n_off // 2
    if n_tot == 0:
        continue
    f = n_off / n_tot; se = 2 * math.sqrt(max(npar, 1)) / n_tot
    right = sel & (re > 0.5 + 1e-9)
    y = (re[right] - 0.5) * L(im[right])
    yq = np.quantile(y, [0.25, 0.5, 0.75]) if len(y) else [float("nan")] * 3
    t_on = np.sort(im[sel & on])
    gaps = np.diff(t_on) * L(t_on[:-1]) / math.pi if len(t_on) > 2 else np.zeros(0)
    r = (np.minimum(gaps[:-1], gaps[1:]) / np.maximum(gaps[:-1], gaps[1:])).mean() if len(gaps) > 2 else float("nan")
    m = model.get((D, N))
    if m:
        mf = "%.4f ± %.4f" % (m["f_off"], m["f_se"]); my = "%.2f/%.2f/%.2f" % tuple(m["y_q"][:3]); ms = "%.3f %.4f" % (m["s_mean"], m["r_mean"])
        tot_pred += m["f_off"] * n_tot; tot_n += n_tot
    else:
        mf = my = ms = "-"
    out.append("%2d (%6.1f, %6.1f] %5d %4d  %.4f ± %.4f | %s | %.2f/%.2f/%.2f | %s | %.3f %.4f | %s" % (
        N, lo, hi, n_tot, n_off, f, se, mf, yq[0], yq[1], yq[2], my, gaps.mean() if len(gaps) else float("nan"), r, ms))
sel = (im > TMIN) & (im <= T)
n_tot = int(sel.sum()); n_off = int((sel & ~on).sum())
out.append("# razem (%.0f, %.0f]: n_tot = %d, n_off = %d, f = %.4f ± %.4f%s" % (
    TMIN, T, n_tot, n_off, n_off / n_tot, 2 * math.sqrt(n_off / 2) / n_tot,
    (", model (średnia ważona n_tot): %.4f" % (tot_pred / tot_n)) if tot_n else ""))
right = sel & (re > 0.5 + 1e-9)
y = (re[right] - 0.5) * L(im[right])
if len(y):
    out.append("# y = (Re ρ − 1/2)·L_t, Re ρ > 1/2: n = %d, kwartyle %.2f/%.2f/%.2f, q90 %.2f, max %.2f" % (
        len(y), *np.quantile(y, [0.25, 0.5, 0.75, 0.9]), y.max()))
else:
    out.append("# brak zer poza prostą")
for s1 in SIG:
    cnt = int((sel & (re > s1)).sum())
    pred = ""
    if bj:
        k = min(range(len(bjs)), key=lambda i: abs(bjs[i] - s1))
        pred = " | M1-BJ c⁺(%.2f)·ΔT = %.1f ± %.1f" % (bjs[k], bj["cplus"][k] * (T - TMIN), bj["cplus_se"][k] * (T - TMIN))
    out.append("# zera z Re ρ > %.2f w (%.0f, %.0f]: %d (na jednostkę t: %.5f ± %.5f)%s" % (
        s1, TMIN, T, cnt, cnt / (T - TMIN), math.sqrt(max(cnt, 1)) / (T - TMIN), pred))
t_on = np.sort(im[sel & on]); gaps = np.diff(t_on) * L(t_on[:-1]) / math.pi
r = np.minimum(gaps[:-1], gaps[1:]) / np.maximum(gaps[:-1], gaps[1:])
out.append("# odstępy zer na prostej (s = Δt·L_t/π): n = %d, średnia %.3f, war. %.3f, P(s<0.25) %.4f, P(s<0.5) %.4f, r = %.4f ± %.4f" % (
    len(gaps), gaps.mean(), gaps.var(), (gaps < 0.25).mean(), (gaps < 0.5).mean(), r.mean(), r.std() / math.sqrt(len(r))))
txt = "\n".join(out) + "\n"
print(txt)
open("out/m1_porownanie_D%d_T%d.txt" % (D, int(T)), "w", encoding="utf-8").write(txt)

# -*- coding: utf-8 -*-
"""
P3 (B §3): odległość zer poza prostą od najbliższego „przecięcia” składowych rodzajowych na prostej.

Wejście: out/zq_skladowe_D<D>_<t0>_<t1>.txt (kod/zq_skladowe: t, F_1..F_h, kontrola) oraz certyfikowana lista zer
out/zq_cert_D<D>_T<T>_zeros.csv. Przecięcie: punkt t, w którym zmienia się indeks największej |F_k| (dla h = 2:
|F_1| = |F_2|); położenie z interpolacji liniowej |F_i| − |F_j| między węzłami siatki.
Statystyka: d = odległość Im ρ (Re ρ > 1/2, jedno zero z pary) od najbliższego przecięcia, w jednostkach lokalnego
średniego odstępu wszystkich zer π/L_t, L_t = log(t√|D|/2π). Porównanie: te same d dla punktów losowych
(jednostajnych w t) oraz dla zer NA prostej. Wynik: mediana, P(d > 0.5), histogram.
Rozszerzenie 19.10.2026 (rejestracja P3 w B §3, bez zmiany statystyki d):
  (a) h ≥ 3: rozkład PAR składowych (dwie największe |F_k| w węźle siatki najbliższym Im ρ) dla zer poza prostą,
      z porównaniem do punktów losowych i zer na prostej;
  (b) h = 2: porównanie z modelem M1-RM (out/m1_rm.json, komórki z t_equiv ∈ (t0, t1], histogramy d zsumowane):
      mediana i P(d > 1/2) modelu, statystyka KS liczona na krawędziach kosza 0.1 (dolne oszacowanie prawdziwego KS,
      bo histogram modelu ma rozdzielczość 0.1) z asymptotycznym p (rozkład Kołmogorowa, n = liczba zer poza prostą).
Użycie: python kod/p3_przeciecia.py D T t0 t1
Wyjście: out/p3_D<D>_T<T>.txt (UTF-8).
"""
import sys, math, json, os
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

D = int(sys.argv[1]); T = int(sys.argv[2]); t0 = float(sys.argv[3]); t1 = float(sys.argv[4])
L = lambda t: np.log(t * math.sqrt(-D) / (2 * math.pi))
fn = "out/zq_skladowe_D%d_%g_%g.txt" % (D, t0, t1)
head = open(fn, encoding="utf-8").readline().strip()
dat = np.loadtxt(fn, comments="#")
t = dat[:, 0]; F = dat[:, 1:-1]; ctrl = dat[:, -1]
h = F.shape[1]
names = [w for w in head.split() if w.startswith("F[")]
if len(names) != h:
    names = ["F%d" % (k + 1) for k in range(h)]
A = np.abs(F)
imax = A.argmax(axis=1)
cross = []
for i in range(len(t) - 1):
    if imax[i] != imax[i + 1]:
        a, b = imax[i], imax[i + 1]
        g0 = A[i, a] - A[i, b]; g1 = A[i + 1, a] - A[i + 1, b]
        frac = g0 / (g0 - g1) if g0 != g1 else 0.5
        cross.append(t[i] + frac * (t[i + 1] - t[i]))
cross = np.array(cross)
rows = [l.strip().split(",") for l in open("out/zq_cert_D%d_T%d_zeros.csv" % (D, T), encoding="utf-8")][1:]
typ = np.array([r[0] for r in rows]); re = np.array([float(r[1]) for r in rows]); im = np.array([float(r[2]) for r in rows])
sel = (im > t0) & (im < t1)
off = im[sel & (re > 0.5 + 1e-9)]
on = im[sel & (typ == "on")]
rng = np.random.default_rng(3)
rnd = rng.uniform(t0, t1, size=10 * max(len(off), 1))


def dist(pts):
    if len(cross) == 0 or len(pts) == 0:
        return np.zeros(0)
    idx = np.searchsorted(cross, pts)
    lo = cross[np.clip(idx - 1, 0, len(cross) - 1)]; hi = cross[np.clip(idx, 0, len(cross) - 1)]
    d = np.minimum(np.abs(pts - lo), np.abs(pts - hi))
    return d * L(pts) / math.pi


d_off, d_on, d_rnd = dist(off), dist(on), dist(rnd)
bins = np.arange(0, 2.0001, 0.1)
out = ["# P3, D = %d, t ∈ (%g, %g), h = %d składowych; siatka krok %.4g, max kontrola (|Im|, promień) = %.1e" % (
    D, t0, t1, h, t[1] - t[0], ctrl.max()),
    "# przecięć (zmiana największej |F_k|): %d, tj. %.3f na średni odstęp zer" % (
        len(cross), len(cross) / ((t1 - t0) * L(0.5 * (t0 + t1)) / math.pi)),
    "# odległość od najbliższego przecięcia w jednostkach π/L_t:  n, mediana, średnia, P(d>0.5), P(d>1)"]
for name, d in (("zera poza prostą", d_off), ("zera na prostej", d_on), ("punkty losowe", d_rnd)):
    if len(d):
        out.append("# %-18s %6d  %.3f  %.3f  %.4f  %.4f" % (name, len(d), np.median(d), d.mean(), (d > 0.5).mean(), (d > 1).mean()))
out.append("# histogram d (krok 0.1, do 2): poza prostą %s | losowe %s" % (
    np.histogram(d_off, bins=bins)[0].tolist(), np.histogram(d_rnd, bins=bins)[0].tolist()))

# (a) rozkład par dwóch największych składowych (h >= 3)
if h >= 3:
    def pairs(pts):
        idx = np.clip(np.searchsorted(t, pts), 0, len(t) - 1)
        cnt = {}
        for i in idx:
            k = tuple(sorted(np.argsort(A[i])[-2:]))
            cnt[k] = cnt.get(k, 0) + 1
        return cnt
    allp = [(i, j) for i in range(h) for j in range(i + 1, h)]
    p_off, p_on, p_rnd = pairs(off), pairs(on), pairs(rnd)
    out.append("# pary dwóch największych |F_k| w węźle najbliższym Im ρ (udziały; n: poza %d, na prostej %d, losowe %d):" % (
        len(off), len(on), len(rnd)))
    out.append("# %-24s %8s %8s %8s" % ("para", "poza", "na pr.", "losowe"))
    for p in allp:
        out.append("# %-24s %8.3f %8.3f %8.3f" % ("%s,%s" % (names[p[0]], names[p[1]]), p_off.get(p, 0) / max(len(off), 1),
                                                   p_on.get(p, 0) / max(len(on), 1), p_rnd.get(p, 0) / max(len(rnd), 1)))
    # test chi-kwadrat: rozkład par przy zerach poza prostą vs przy punktach losowych (oczekiwane z losowych)
    e = np.array([p_rnd.get(p, 0) / max(len(rnd), 1) for p in allp]) * len(off)
    o = np.array([p_off.get(p, 0) for p in allp], dtype=float)
    m = e > 0
    chi2 = float(((o[m] - e[m]) ** 2 / e[m]).sum())
    try:
        from scipy.stats import chi2 as chi2dist
        pch = float(chi2dist.sf(chi2, m.sum() - 1))
    except Exception:
        pch = float("nan")
    out.append("# chi² par (poza prostą vs losowe) = %.1f, df = %d, p = %.2e" % (chi2, int(m.sum()) - 1, pch))

# (b) porównanie z modelem M1-RM (h = 2)
if h == 2 and os.path.exists("out/m1_rm.json") and len(d_off):
    j = json.load(open("out/m1_rm.json", encoding="utf-8"))
    cells = [c for c in j["cells"] if c["D"] == D and t0 < c["t_equiv"] <= t1 and c.get("p3_hist") is not None]
    if cells:
        hm = np.array([c["p3_hist"] for c in cells], dtype=float).sum(axis=0)
        wN = np.array([c["n_off_pairs"] for c in cells], dtype=float)
        med_m = float((np.array([c["p3_med"] for c in cells]) * wN).sum() / wN.sum())
        gt_m = float((np.array([c["p3_gt_half"] for c in cells]) * wN).sum() / wN.sum())
        hd = np.histogram(d_off, bins=bins)[0].astype(float)
        cm = np.concatenate([[0], np.cumsum(hm) / max(hm.sum(), 1)])
        cd = np.concatenate([[0], np.cumsum(hd) / len(d_off)])
        ks = float(np.abs(cm - cd).max())
        n = len(d_off)
        try:
            from scipy.stats import kstwobign
            pks = float(kstwobign.sf(ks * math.sqrt(n)))
        except Exception:
            pks = float("nan")
        out.append("# model M1-RM (out/m1_rm.json, komórki N = %s, t_equiv ∈ (%g, %g], wagi: liczba par): mediana d %.3f, P(d>0.5) %.4f"
                   % ([c["N"] for c in cells], t0, t1, med_m, gt_m))
        out.append("# KS dane vs model na krawędziach kosza 0.1 (dolne oszacowanie): D_KS = %.3f, n = %d, p ≈ %.2e (asymptotyczne; U: p < 1e-3)"
                   % (ks, n, pks))
        out.append("# histogram modelu (znormalizowany do n): %s" % [round(x, 1) for x in (hm / max(hm.sum(), 1) * n).tolist()])
txt = "\n".join(out) + "\n"
print(txt)
open("out/p3_D%d_T%d.txt" % (D, T), "w", encoding="utf-8").write(txt)

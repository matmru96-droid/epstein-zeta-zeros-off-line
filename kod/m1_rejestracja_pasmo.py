# -*- coding: utf-8 -*-
"""
Przewidywania modelu zerowego M1 dla DOWOLNEGO pasma t ∈ (a, b] — ta sama agregacja co kod/m1_rejestracja.py
(band_stats skopiowane 1:1; wejście out/m1_rm.json, out/m1_rm_rowny.json, out/m1_jensen.json z 15.10.2026),
bez nadpisywania out/m1_rejestracja.txt. Powstało 20.10.2026 (IV) do korekty zakresu P8 (pasmo (10², 400], B §3, D9).
Użycie (z katalogu głównego): python kod/m1_rejestracja_pasmo.py a b [D1 D2 ...] [plik=out/m1_rm_P9.json] [plik2=...] [nazwa=P9]
  →  out/m1_rejestracja_pasmo_<a>_<b>[_nazwa].txt (plik = komórki M1-RM, domyślnie rejestracja out/m1_rm.json; 20.10 V: próbka P9)
"""
import json, math, os, sys
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

opts = dict(x.split("=", 1) for x in sys.argv[1:] if "=" in x)      # plik=out/m1_rm_P9.json [plik2=..._rowny.json] [nazwa=P9]
args = [x for x in sys.argv[1:] if "=" not in x]
a = float(args[0]); b = float(args[1])
FORMY = [int(x) for x in args[2:]] or [-56, -23, -31, -59, -20, -24, -40, -52, -84, -120, -228]
PLIK = opts.get("plik", "out/m1_rm.json"); PLIK2 = opts.get("plik2", PLIK.replace(".json", "_rowny.json") if "plik" in opts else "out/m1_rm_rowny.json")
NAZWA = opts.get("nazwa", "")
SIG = [0.6, 0.7, 0.8, 0.9, 1.0]


def load(fn):
    if not os.path.exists(fn):
        return {}
    cells = {}
    for c in json.load(open(fn, encoding="utf-8"))["cells"]:
        cells[(c["D"], c["N"])] = c
    return cells


rm = load(PLIK)
rm2 = load(PLIK2)
bj = json.load(open("out/m1_jensen.json", encoding="utf-8")) if os.path.exists("out/m1_jensen.json") else {}
bins_y = np.arange(0, 4.0001, 0.1)


def band_stats(cells, D, a, b):
    """Średnie ważone gęstością zer po t ∈ (a, b]; interpolacja liniowa między całkowitymi N (jak kod/m1_rejestracja.py)."""
    ts = np.exp(np.linspace(math.log(a), math.log(b), 400))
    Ls = np.log(ts * math.sqrt(-D) / (2 * math.pi))
    dens = Ls / math.pi * np.gradient(ts)
    Nt = 2 * Ls
    Ns = sorted(N for (d, N) in cells if d == D)
    if not Ns:
        return None

    def interp(key, idx=None):
        vals = []
        for N in Ns:
            v = cells[(D, N)][key]
            if v is None:
                vals.append(np.nan)
            else:
                vals.append(v[idx] if idx is not None else v)
        return np.interp(np.clip(Nt, Ns[0], Ns[-1]), Ns, vals)
    f = interp("f_off")
    out = dict(f=float((f * dens).sum() / dens.sum()), n_tot=float(dens.sum()),
               r=float((interp("r_mean") * dens).sum() / dens.sum()),
               s_lt5=float((interp("s_lt", 1) * dens).sum() / dens.sum()),
               s_lt25=float((interp("s_lt", 0) * dens).sum() / dens.sum()))
    H = np.zeros(len(bins_y) - 1); W = 0.0
    dgt = np.zeros(3)
    for N in Ns:
        c = cells[(D, N)]
        w = float((dens * (f / 2) * (np.round(Nt) == N)).sum())
        if c["n_off_pairs"] > 0 and w > 0:
            hist = np.array(c["y_hist"], float)
            H += w * hist / c["n_off_pairs"]; W += w
            dgt += w * np.array(c["d_gt"], float) / c["n_off_pairs"]
    if W > 0:
        cdf = np.concatenate([[0], np.cumsum(H) / W])
        q = [float(np.interp(p, cdf, bins_y)) for p in (0.25, 0.5, 0.75, 0.9)]
        out["y_q"] = q; out["y_over4"] = float(1 - cdf[-1]); out["d_gt"] = (dgt / W).tolist(); out["pairs"] = W
    if any(cells[(D, N)].get("p3_med") is not None for N in Ns):
        out["p3_med"] = float((interp("p3_med") * dens).sum() / dens.sum())
        out["p3_gt"] = float((interp("p3_gt_half") * dens).sum() / dens.sum())
        out["p3_rand_gt"] = float((interp("p3_rand_gt_half") * dens).sum() / dens.sum())
    return out


lines = ["# Przewidywania M1 dla pasma t ∈ (%g, %g] (kod/m1_rejestracja_pasmo.py, 20.10.2026; agregacja jak kod/m1_rejestracja.py" % (a, b),
         "# z komórek %s (S=10000, ziarno 20261015); komórki o N poniżej najmniejszej policzonej są obcięte do niej)." % PLIK,
         "# M1-RM: f = N_off/N_tot; kwartyle y; P(d > 0.1/0.25/0.5) wśród par (d = Re ρ − 1/2); r, P(s<0.5) zer na prostej;",
         "# P3 (h = 2): P(odległość od przecięcia > 0.5) dla zer poza prostą / dla punktów losowych.",
         "# M1-BJ: oczekiwana liczba zer z Re ρ > σ1 w paśmie (c⁺(σ1)·(b−a)) ± se MC.",
         "# 'rowny' = wariant kontrolny podziału rozmiarów CUE (niepewność systematyczna modelu)."]
res = {}
for D in FORMY:
    lines.append("")
    hh = bj.get(str(D), {}).get("h", "?")
    lines.append("## D = %d (h = %s)" % (D, hh))
    s = band_stats(rm, D, a, b)
    if s is None:
        lines.append("brak komórek M1-RM")
        continue
    s2 = band_stats(rm2, D, a, b) if rm2 else None
    key = "%d:%g-%g" % (D, a, b)
    res[key] = dict(rm=s, rm_rowny=s2)
    txt = "(%g, %g]: N_tot ≈ %.0f; f_RM = %.4f" % (a, b, s["n_tot"], s["f"])
    if s2:
        txt += " (rowny %.4f)" % s2["f"]
    if "y_q" in s:
        txt += "; y kwartyle %.2f/%.2f/%.2f, q90 %.2f; P(d>.1/.25/.5) = %.3f/%.3f/%.4f" % (*s["y_q"], *s["d_gt"])
    txt += "; r = %.4f, P(s<.5) = %.4f" % (s["r"], s["s_lt5"])
    if "p3_gt" in s:
        txt += "; P3: P(>0.5) = %.4f (los. %.3f), med %.3f" % (s["p3_gt"], s["p3_rand_gt"], s["p3_med"])
    lines.append(txt)
    if str(D) in bj:
        sg = bj["meta"]["sigmas"]; cp = bj[str(D)]["cplus"]; cse = bj[str(D)]["cplus_se"]
        parts = []
        for s1 in SIG:
            k = min(range(len(sg)), key=lambda i: abs(sg[i] - s1))
            parts.append("Re>%.1f: %.1f±%.1f" % (sg[k], cp[k] * (b - a), cse[k] * (b - a)))
        lines.append("    M1-BJ zera w paśmie: " + ", ".join(parts))
        res[key]["bj"] = {("%.2f" % sg[k]): [cp[k] * (b - a), cse[k] * (b - a)] for k in range(len(sg))}
txt = "\n".join(lines) + "\n"
print(txt)
fn = "out/m1_rejestracja_pasmo_%g_%g%s" % (a, b, ("_" + NAZWA) if NAZWA else "")
open(fn + ".txt", "w", encoding="utf-8").write(txt)
json.dump(res, open(fn + ".json", "w", encoding="utf-8"), ensure_ascii=False)

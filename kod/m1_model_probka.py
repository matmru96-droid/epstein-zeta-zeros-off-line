# -*- coding: utf-8 -*-
"""
M1-RM dla DODATKOWEJ próbki form (P9, 20.10.2026 V): ten sam model i kod co kod/m1_model.py (import, bez zmian w modelu),
ta sama liczba losowań S = 10000 i ziarno 20261015, inna lista form i inne pliki wyjściowe (out/m1_rm_<nazwa>.txt/.json),
żeby nie nadpisać rejestracji Z2 (out/m1_rm.json z 15.10.2026).
Użycie (z katalogu głównego): python kod/m1_model_probka.py <nazwa> D1 D2 ... [rowny]
"""
import os, sys, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import m1_model as M
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

nazwa = sys.argv[1]
rowny = "rowny" in sys.argv
formy = [int(x) for x in sys.argv[2:] if x != "rowny"]
S, seed = 10000, 20261015
if rowny:
    M.PODZIAL = "rowny"
rng = np.random.default_rng(seed)
t0 = time.time()
res = {"meta": dict(S=S, seed=seed, podzial=M.PODZIAL, numpy=np.__version__, python=sys.version.split()[0], TOL=M.TOL,
                    M_GRID=M.M_GRID, T_MIN=M.T_MIN, T_MAX=M.T_MAX, data="2026-10-20", probka=nazwa, formy=formy,
                    model="CUE real-form, components independent, weights 1 (real chars) / 2 (complex pairs); kod/m1_model.py bez zmian"),
       "cells": []}
lines = ["# M1-RM: model macierzy losowych dla Z_Q (kod/m1_model.py przez kod/m1_model_probka.py), próbka %s, S=%d, seed=%d%s" % (nazwa, S, seed, " (rowny)" if rowny else ""),
         "# f_off = N_off/N_tot; y = (Re ρ − 1/2)·log(t√|D|/2π); d = Re ρ − 1/2; s = odstęp zer NA prostej / (2π/N);",
         "# r = <min/max> sąsiednich odstępów (GUE 0.5996, Poisson 0.3863); P3: odległość zera poza prostą od najbliższego",
         "# przecięcia |F1| = |F2| (w średnich odstępach 2π/N), mediana i P(>0.5); 'los' = to samo dla punktów losowych."]
for D in formy:
    h, pairs, npairs = M.structure(D)
    lines.append("")
    lines.append("## D = %d: h = %d, pary rodzajowe %s, pary zespolone %d" % (D, h, pairs, npairs))
    lines.append("N  t_equiv   f_off±se        y_q25 y_q50 y_q75 y_q90 y_max  P(d>.1) P(d>.25) P(d>.5)  s_mean s_var P(s<.5) r      P3med P3>.5 los_med los>.5  bad amb mism")
    for N in M.n_range(D):
        c = M.sample_cell(D, N, S, rng, want_p3=True)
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
suffix = "_" + nazwa + ("_rowny" if rowny else "")
with open("out/m1_rm%s.txt" % suffix, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
with open("out/m1_rm%s.json" % suffix, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False)
print("zapisano out/m1_rm%s.txt, czas %.0f s" % (suffix, dt))

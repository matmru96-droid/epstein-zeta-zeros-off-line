# -*- coding: utf-8 -*-
"""
Porównanie dwóch list zer z kod/zq_cert.c (pliki ..._zeros.csv): liczby zer na prostej i poza nią oraz największe
różnice położeń po posortowaniu (test równoważności dwóch ewaluatorów tej samej funkcji, np. forma (a,b,c) wobec
metody rodzajowej). Użycie: python kod/porownaj_zera.py A_zeros.csv B_zeros.csv [tol=1e-7]
Wyjście: jedna linia z liczbami i werdykt ZGODNE/NIEZGODNE (kod wyjścia 0/1). 20.10.2026 (III).
"""
import csv, sys
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


def wczytaj(fn):
    on, off = [], []
    with open(fn, encoding="utf-8") as f:
        for r in list(csv.reader(f))[1:]:
            if not r:
                continue
            (on if r[0] == "on" else off).append((round(float(r[1]), 9), round(float(r[2]), 9)))
    return sorted(on), sorted(off)


A = wczytaj(sys.argv[1]); B = wczytaj(sys.argv[2]); tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7
ok = len(A[0]) == len(B[0]) and len(A[1]) == len(B[1])
don = max([abs(x[1] - y[1]) for x, y in zip(A[0], B[0])] + [0.0])
doff = max([max(abs(x[0] - y[0]), abs(x[1] - y[1])) for x, y in zip(A[1], B[1])] + [0.0])
print("on %d %d off %d %d max roznice %.3g %.3g" % (len(A[0]), len(B[0]), len(A[1]), len(B[1]), don, doff))
print("ZGODNE" if ok and don < tol and doff < tol else "NIEZGODNE")
sys.exit(0 if ok and don < tol and doff < tol else 1)

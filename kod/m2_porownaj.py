# -*- coding: utf-8 -*-
"""
M2 (B §5, protokół 15.10.2026): porównanie statystyk zer Z_Q z modelem surogatowym Z_sur (kod/zq_cert.c, ZQ_SUR=s).
Wejście: out/zq_cert_D<D>_T<T>_zeros.csv (Z_Q) i out/zq_cert_D<D>_T<T>_sur<s>_zeros.csv, s = 1..S (Z_sur, losowania τ),
τ_k z dziennika out/zq_cert_D<D>_T<T>_sur<s>.txt (wiersz „tau =”).
Statystyki w paśmie Im ρ ∈ (a, b] (konwencja ULTRAPLAN §9.2: para ρ, 1−ρ̄ = dwa zera; zera z Re ρ > 1 wliczone,
dla Z_sur liczone w prostokącie [1−σ_R, σ_R] — konwencja z dziennika):
  f = N_off/N_tot;  y = (Re ρ − ½)·L (Re ρ > ½): mediana i kwartyle;  P(Re ρ > 1);
  r = ⟨min/max sąsiednich odstępów zer NA prostej⟩ (odstępy liczone wewnątrz bloków).
Skala L: dla Z_Q L_t = log(t√|D|/2π); dla Z_sur L_{t+τ̄} (składowe przesunięte o τ_k, gęstość zer jak w t + τ_k).
Błędy: Z_Q — bootstrap po blokach szerokości `blok` (2000 losowań, seed 20261019); Z_sur — rozrzut między losowaniami
(odchylenie standardowe / √S) oraz bootstrap blokowy listy połączonej. Próg B §5: różnica poza 3σ (σ² = σ_Q² + σ_sur²).
Użycie: python kod/m2_porownaj.py D T [S=5] [a=100] [b=T] [blok=100] [sufiks=sur|sur2]
Wyjście: out/m2_porownanie_D<D>_T<T>.txt (UTF-8).
sufiks=sur2 (K6b, 28.10.2026): surogat M2′ zachowujący szkielet (kod/zq_cert.c, ZQ_SUR2=s, B §5 (f)); pliki
out/zq_cert_D<D>_T<T>_sur2_<s>_zeros.csv i ..._sur2_<s>.txt (jedno τ w wierszu „tau =”), wyjście
out/m2_porownanie_D<D>_T<T>_sur2.txt; domyślnie sufiks=sur (M2, bez zmian).
Losowanie bez „CERTYFIKAT ZAMKNIETY” w dzienniku albo z cert min 0 w CSV jest ODRZUCANE z agregatu (wypisane w wierszu seeda,
nie wchodzi do „Z_sur razem” ani do różnic Z_Q − Z_sur) — B §8 (a): wynik bez certyfikatu nie jest dana do porownania.
Odbiór M2′ (recenzja K6b 28.10.2026): skrypt PRZERYWA, gdy dziennik _sur2_<s>.txt ma wiersz testowy („TEST: ZQ_SUR2_TAU”,
„ZQ_SUR2_CENTR=0”, „bez odbicia (ZQ_SUR2_REFL=0)”) albo „niezgodnych kresow: N” z N > 0 (rozłączne kresy enklozur = błąd FLINT
lub kodu; kod zwraca wtedy kulę nieokreśloną, certyfikat pozostaje rygorystyczny, ale przebieg wymaga wyjaśnienia); wypisuje N_0
(zera rzeczywiste Z_sur′ w pasku, nie wchodzą do N_tot; B §5 (f) doprecyzowanie (ii)).
"""
import sys, math, os, re as regex
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8")   # komunikaty PRZERWANE w konsoli cp1250

SUFIKS = "sur"                                  # sur: pliki _sur<s> (M2); sur2: pliki _sur2_<s> (M2′, K6b)
_arg = []
for _x in sys.argv[1:]:
    if _x.startswith("sufiks="): SUFIKS = _x[len("sufiks="):]
    else: _arg.append(_x)
if SUFIKS not in ("sur", "sur2"): sys.exit("sufiks musi byc sur albo sur2")
sys.argv = sys.argv[:1] + _arg
WZ = "_sur%d" if SUFIKS == "sur" else "_sur2_%d"   # wzorzec przyrostka pliku losowania s
D = int(sys.argv[1]); T = int(sys.argv[2])
S = int(sys.argv[3]) if len(sys.argv) > 3 else 5
a = float(sys.argv[4]) if len(sys.argv) > 4 else 100.0
b = float(sys.argv[5]) if len(sys.argv) > 5 else float(T)
blok = float(sys.argv[6]) if len(sys.argv) > 6 else 100.0
rng = np.random.default_rng(20261019)
NB = 2000


def wczytaj(fn):
    rows = [l.strip().split(",") for l in open(fn, encoding="utf-8")][1:]
    typ = np.array([r[0] for r in rows]); re_ = np.array([float(r[1]) for r in rows]); im = np.array([float(r[2]) for r in rows])
    cert = np.array([int(r[4]) for r in rows])
    return typ, re_, im, cert


def bloki(typ, re_, im, tau):
    """lista bloków: (n_tot, n_off, n_gt1, y[], r[])"""
    out = []
    edges = np.arange(a, b + 1e-9, blok)
    if edges[-1] < b - 1e-9: edges = np.append(edges, b)
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (im > lo) & (im <= hi)
        on = np.sort(im[sel & (typ == "on")])
        offr = re_[sel & (typ == "off")]; offi = im[sel & (typ == "off")]
        ntot = int(sel.sum()); noff = int((typ[sel] == "off").sum())
        Lt = np.log((offi + tau) * math.sqrt(-D) / (2 * math.pi))
        pas = (offr > 0.5) & (offr <= 1.0)                  # pas 1/2 < Re rho <= 1 (dla Z_Q zawsze wszystkie)
        y = (offr[pas] - 0.5) * Lt[pas]
        sp = np.diff(on)
        r = np.minimum(sp[:-1], sp[1:]) / np.maximum(sp[:-1], sp[1:]) if len(sp) > 1 else np.zeros(0)
        n1 = int((offr > 1.0).sum())                         # zera z Re > 1 (jedno z pary); para D-H = 2 zera
        out.append((ntot, noff, n1, y, r))
    return out


def staty(bl):
    ntot = sum(x[0] for x in bl); noff = sum(x[1] for x in bl); n1 = sum(x[2] for x in bl)
    y = np.concatenate([x[3] for x in bl]); r = np.concatenate([x[4] for x in bl])
    q = np.percentile(y, [25, 50, 75]) if len(y) else np.full(3, np.nan)
    npas = noff - 2 * n1                                     # zera poza prosta w pasie 0 <= Re <= 1
    return dict(ntot=ntot, noff=noff, f=noff / max(ntot, 1), fpas=npas / max(ntot - 2 * n1, 1), p1=2 * n1 / max(noff, 1),
                y25=q[0], y50=q[1], y75=q[2], r=r.mean() if len(r) else np.nan, npar=noff // 2, nr=len(r))


def boot(bl):
    vals = {k: [] for k in ("f", "fpas", "y50", "r", "p1")}
    for _ in range(NB):
        idx = rng.integers(0, len(bl), len(bl))
        s = staty([bl[i] for i in idx])
        for k in vals: vals[k].append(s[k])
    return {k: float(np.nanstd(v)) for k, v in vals.items()}


KEYS = ("f", "fpas", "y50", "r", "p1")
NAZWA = "M2: Z_Q vs Z_sur" if SUFIKS == "sur" else "M2′ (tryb sur2, B §5 (f)): Z_Q vs Z_sur′"
lines = ["# %s, D = %d, T = %d, pasmo (%g, %g], bloki %g; dane out/zq_cert_D%d_T%d%s_zeros.csv" % (NAZWA, D, T, a, b, blok, D, T, "[_sur<s>]" if SUFIKS == "sur" else "[_sur2_<s>]"),
         "# konwencja: para = dwa zera; Z_sur w prostokącie z dziennika; L dla Z_sur w t + τ̄; błędy: bootstrap blokowy (Z_Q), rozrzut losowań/√S i bootstrap (Z_sur)"]
typ, re_, im, cert = wczytaj("out/zq_cert_D%d_T%d_zeros.csv" % (D, T))
blQ = bloki(typ, re_, im, 0.0); sQ = staty(blQ); eQ = boot(blQ)
lines.append("# Z_Q : N_tot %5d, N_off %4d, f = %.4f ± %.4f, f_pas = %.4f, y q25/q50/q75 = %.2f/%.2f/%.2f (±%.2f), r = %.4f ± %.4f, P(Re>1) = %.3f, cert min %d" % (
    sQ["ntot"], sQ["noff"], sQ["f"], eQ["f"], sQ["fpas"], sQ["y25"], sQ["y50"], sQ["y75"], eQ["y50"], sQ["r"], eQ["r"], sQ["p1"], cert.min()))
surs = []
for s in range(1, S + 1):
    fn = ("out/zq_cert_D%d_T%d" + WZ + "_zeros.csv") % (D, T, s)
    if not os.path.exists(fn): continue
    log = open(("out/zq_cert_D%d_T%d" + WZ + ".txt") % (D, T, s), encoding="utf-8", errors="replace").read()
    m = regex.search(r"tau =([ 0-9.]+)", log)
    tau = np.array([float(x) for x in m.group(1).split()]) if m else np.zeros(1)
    konw = regex.search(r"KONWENCJA: zliczane sa zera w (\[[^\n]*\])", log)
    n0 = regex.search(r"=> N_0 = (-?\d+) zer", log)
    if SUFIKS == "sur2":                                 # odbiór M2′: wiersze testowe i niezgodne kresy dyskwalifikują przebieg
        for zn in ("TEST: ZQ_SUR2_TAU", "ZQ_SUR2_CENTR=0", "bez odbicia (ZQ_SUR2_REFL=0)"):
            if zn in log: sys.exit("PRZERWANE: dziennik losowania %d zawiera wiersz testowy „%s” (nie losowanie M2′)" % (s, zn))
        nk = regex.search(r"niezgodnych kresow: (\d+)", log)
        if nk is None: sys.exit("PRZERWANE: dziennik losowania %d bez wiersza „# sur2: kule …; niezgodnych kresow: N” (przebieg nieukończony?)" % s)
        if int(nk.group(1)) > 0: sys.exit("PRZERWANE: dziennik losowania %d: niezgodnych kresow = %s > 0 (rozłączne enklozury — błąd FLINT lub kodu, wyjaśnić przed odbiorem)" % (s, nk.group(1)))
    wyn = regex.search(r"# WYNIK[^\n]*", log)
    typs, res, ims, certs = wczytaj(fn)
    bl = bloki(typs, res, ims, float(tau.mean())); st = staty(bl); eb = boot(bl)
    zamkniety = bool(wyn and "ZAMKNIETY" in wyn.group(0)) and certs.min() >= 1
    if zamkniety: surs.append((s, bl, st, eb))
    lines.append("# Z_sur s=%d (τ̄ = %.2f%s): N_tot %5d, N_off %4d, f = %.4f ± %.4f, f_pas = %.4f, y q50 = %.2f ± %.2f, r = %.4f ± %.4f, P(Re>1) = %.3f, cert min %d; %s%s%s" % (
        s, tau.mean(), ", " + konw.group(1) if konw else "", st["ntot"], st["noff"], st["f"], eb["f"], st["fpas"], st["y50"], eb["y50"], st["r"], eb["r"], st["p1"], certs.min(),
        ("CERTYFIKAT ZAMKNIETY" if zamkniety else "BEZ CERTYFIKATU"),
        ("; N_0 = %s (zera rzeczywiste w pasku, poza N_tot)" % n0.group(1)) if (SUFIKS == "sur2" and n0) else "",
        "" if zamkniety else " — ODRZUCONY Z AGREGATU (B §8 (a): bez certyfikatu nie wchodzi do porownania)"))
if surs:
    n = len(surs)
    pooled = staty([x for _, bl, _, _ in surs for x in bl])
    ep = boot([x for _, bl, _, _ in surs for x in bl])
    lines.append("# Z_sur razem (%d losowań): N_tot %d, N_off %d, f = %.4f, y q25/q50/q75 = %.2f/%.2f/%.2f, r = %.4f, P(Re>1) = %.3f" % (
        n, pooled["ntot"], pooled["noff"], pooled["f"], pooled["y25"], pooled["y50"], pooled["y75"], pooled["r"], pooled["p1"]))
    lines.append("# różnice Z_Q − Z_sur (σ² = σ_Q² + σ_sur²; σ_sur = max(rozrzut losowań/√S, bootstrap listy połączonej)):")
    for k, nm in zip(KEYS, ("f", "f_pas", "mediana y", "r", "P(Re>1)")):
        vs = np.array([st[k] for _, _, st, _ in surs])
        s_sur = max(vs.std(ddof=1) / math.sqrt(n) if n > 1 else 0.0, ep[k])
        diff = sQ[k] - pooled[k]; sig = math.sqrt(eQ[k] ** 2 + s_sur ** 2)
        lines.append("#   %-10s Z_Q %.4f, Z_sur %.4f (losowania: %s), różnica %+.4f, σ %.4f, z = %+.2f %s" % (
            nm, sQ[k], pooled[k], " ".join("%.4f" % v for v in vs), diff, sig, diff / sig if sig > 0 else float("nan"),
            "POZA 3σ" if sig > 0 and abs(diff) > 3 * sig else "w 3σ"))
else:
    lines.append("# brak plików Z_sur")
txt = "\n".join(lines) + "\n"
print(txt)
open("out/m2_porownanie_D%d_T%d%s.txt" % (D, T, "" if SUFIKS == "sur" else "_sur2"), "w", encoding="utf-8").write(txt)

# -*- coding: utf-8 -*-
"""
Z7 — analiza P1–P9 (K9 część 1, 28.10.2026; ULTRAPLAN 11.4 K9, B §4 „Statystyka” i dopisek 28.10, B §3 rejestracje).
Zbiera WSZYSTKIE certyfikowane listy zer T = <T> (out/zq_cert_D<D>_T<T>.txt z wierszem „CERTYFIKAT ZAMKNIETY” i
..._zeros.csv), liczy w paśmie (a, b] te same statystyki co kod/z2_test_u.py (funkcje model_band, dane_band, trend_f
przepisane — kontrola: wartości muszą odtworzyć out/z2_test_D<D>_T<T>.txt), dokłada bootstrap po blokach (B §4; trzy
szerokości bloków: blok, blok/2, blok/4), błąd r z poprawką na autokorelację sąsiednich r_i (σ_AC), łączy formy (Stouffer,
średnia ważona i nieważona) i stosuje korektę na wielokrotne porównania (Holm w obrębie rodziny testów; Bonferroni tam,
gdzie rejestracja tak mówi — P2), czyta gotowe wyniki P3 (out/p3_D<D>_T<T>.txt), Z6b (out/z6b_heurystyka.json /
out/z6b_szkielet.txt), M2/M2′ (out/m2_porownanie_D<D>_T<T>[_sur2].txt; tylko losowania z certyfikatem) i wypisuje
STAN WERDYKTÓW wobec rejestracji B §3 (klauzula po klauzuli: SPEŁNIONE / NIESPEŁNIONE dotąd / CZEKA). Wszystko NUMERYCZNE
(certyfikat Arb w prostokącie, konwencja ULTRAPLAN §9.2); bez sprawdzenia przez człowieka. Narzędzie powtarzalne (ziarno
bootstrapu na formę): uruchamiać po każdym odbiorze; wiążący jest przebieg po komplecie danych (plik z datą).
Po recenzji niezależnej 28.10 (B §9 K9 cz. 1 (e)): U(P3) tylko zbiór potwierdzający, certyfikat losowań M2, ziarno na formę,
glob M2 z dokładnym T, kontrola rozszerzona (P(s<½), E s, kierunek KS, trend, P1a, NaN, pasmo), σ_AC, P7 z nachylenia f.
Użycie: python kod/z7_analiza.py [a=100] [b=T] [blok=100] [T=1000] [NB=2000]
Wyjście: out/z7_tabele.txt (UTF-8), out/z7_tabele.json (przy niedomyślnym paśmie: out/z7_tabele_a<a>_b<b>.*)
"""
import sys, os, re, json, math, glob, time, platform
import numpy as np
import scipy
from scipy import stats
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
T0 = time.time()

opts = dict(x.split("=", 1) for x in sys.argv[1:] if "=" in x)
T = int(opts.get("T", 1000))
A = float(opts.get("a", 100)); B_ = float(opts.get("b", T)); BLOK = float(opts.get("blok", 100)); NB = int(opts.get("NB", 2000))
if not (0 < A < B_ <= T): sys.exit("wymagane 0 < a < b <= T (a = %g, b = %g, T = %d)" % (A, B_, T))
if NB < 2: sys.exit("NB musi byc >= 2")
if BLOK <= 0 or BLOK > B_ - A: sys.exit("blok musi byc w (0, b - a]")
SEED = 20261028
ALFA = 2 * stats.norm.sf(3.0)          # 0.0027: dwustronne 3σ (próg „poza 3σ” rejestracji B §3)
SUFIKS = "" if (A == 100 and B_ == T and BLOK == 100) else "_a%g_b%g" % (A, B_)
KONWENCJA = ("prostokąt [1−σ_R, σ_R] × [0.05, T] z kroku 1 zq_cert (σ_R = 1.5 dla form rodzajowych), para ρ, 1−ρ̄ = 2 zera, zera z Re s > 1 "
             "wliczone i podane osobno (kolumna Re>1), zera rzeczywiste N_0 z paska |Im s| ≤ 0.05 osobno (kolumna N_0, nie wchodzą do N_tot)")

# Zbiory form (B §3 ZAMROŻENIE 15.10.2026 i P9 20.10.2026) i liczby klas h (B §3; sprawdzane z komórkami M1)
ZBIORY = {"kontrola h = 1": [-4, -8], "eksploracyjny": [-20, -24, -84],
          "potwierdzajacy": [-40, -52, -148, -120, -228, -840],
          "P9": [-35, -51, -91, -115, -123, -132, -168, -195, -280, -420, -660, -5460]}
H = {-4: 1, -8: 1, -20: 2, -24: 2, -40: 2, -52: 2, -148: 2, -84: 4, -120: 4, -228: 4, -840: 8,
     -35: 2, -51: 2, -91: 2, -115: 2, -123: 2, -132: 4, -168: 4, -195: 4, -280: 4, -420: 8, -660: 8, -5460: 16}
ZBIOR = {D: z for z, l in ZBIORY.items() for D in l}
M1_PLIK = {D: ("out/m1_rm_P9.json" if ZBIOR[D] == "P9" else "out/m1_rm.json") for D in ZBIOR}
M1 = {}
for fn in sorted(set(M1_PLIK.values())):
    if not os.path.exists(fn): sys.exit("brak pliku modelu M1-RM: %s (B §5, kod/m1_model.py)" % fn)
    M1[fn] = {(c["D"], c["N"]): c for c in json.load(open(fn, encoding="utf-8"))["cells"]}
if not os.path.exists("out/m1_jensen.json"): sys.exit("brak out/m1_jensen.json (M1-BJ, kod/m1_jensen.py)")
BJ = json.load(open("out/m1_jensen.json", encoding="utf-8"))
bins_y = np.arange(0, 4.0001, 0.1)
OSTRZEZENIA = []


def wczytaj(D):
    """certyfikowana lista zer formy D (None, gdy brak certyfikatu); N_0 i wiersz WYNIK z dziennika"""
    dz = "out/zq_cert_D%d_T%d.txt" % (D, T); cs = "out/zq_cert_D%d_T%d_zeros.csv" % (D, T)
    if not (os.path.exists(dz) and os.path.exists(cs)): return None
    log = open(dz, encoding="utf-8", errors="replace").read()
    if "CERTYFIKAT ZAMKNIETY" not in log: return None
    rows = [l.strip().split(",") for l in open(cs, encoding="utf-8")][1:]
    typ = np.array([r[0] for r in rows]); re_ = np.array([float(r[1]) for r in rows]); im = np.array([float(r[2]) for r in rows])
    cert = np.array([int(r[4]) for r in rows])
    wyn = re.search(r"# WYNIK D=(-?\d+), T=([0-9.]+): N_tot=(\d+), N_on=(\d+), N_off=(\d+)", log)
    pas = re.findall(r"# pasek \[[^\]]*\] x \[[^\]]*\]: winding (-?\d+) => N_0 = (-?\d+)", log)
    n0 = int(pas[-1][1]) if pas else None
    return dict(typ=typ, re=re_, im=im, cert=cert, on=typ == "on", wynik=(int(wyn.group(3)), int(wyn.group(4)), int(wyn.group(5))) if wyn else None,
                n0=n0, plik=cs)


# ---- funkcje przepisane z kod/z2_test_u.py (15.10/20.10.2026): identyczne obliczenia, jawne D, dodatkowe pola zwracane ----
def L_(D, t): return np.log(t * math.sqrt(-D) / (2 * math.pi))


def model_band(D, lo, hi):
    cells = M1[M1_PLIK[D]]; Ns = sorted(N for (d, N) in cells if d == D)
    if not Ns: return None
    ts = np.exp(np.linspace(math.log(lo), math.log(hi), 300))
    Ls = L_(D, ts); dens = Ls / math.pi * np.gradient(ts); Nt = np.clip(2 * Ls, Ns[0], Ns[-1])
    g = lambda key, idx=None: np.interp(Nt, Ns, [cells[(D, N)][key] if idx is None else cells[(D, N)][key][idx] for N in Ns])
    f = g("f_off")
    out = dict(f=float((f * dens).sum() / dens.sum()), r=float((g("r_mean") * dens).sum() / dens.sum()),
               s_lt5=float((g("s_lt", 1) * dens).sum() / dens.sum()))
    Hh = np.zeros(len(bins_y) - 1); W = 0.0
    for N in Ns:
        c = cells[(D, N)]; w = float((dens * f / 2 * (np.round(Nt) == N)).sum())
        if c["n_off_pairs"] > 0 and w > 0:
            Hh += w * np.array(c["y_hist"], float) / c["n_off_pairs"]; W += w
    cdf = np.concatenate([[0], np.cumsum(Hh) / W]) if W > 0 else None
    out["cdf"] = (lambda y: np.interp(y, bins_y, cdf, right=cdf[-1])) if cdf is not None else None
    out["y_med"] = float(np.interp(0.5, cdf, bins_y)) if cdf is not None else float("nan")
    out["h"] = cells[(D, Ns[0])]["h"]
    return out


def dane_band(D, Z, lo, hi):
    im, re_, on = Z["im"], Z["re"], Z["on"]
    sel = (im > lo) & (im <= hi)
    n_tot = int(sel.sum()); n_off = int((sel & ~on).sum()); npar = n_off // 2
    right = sel & (re_ > 0.5 + 1e-9); y = (re_[right] - 0.5) * L_(D, im[right])
    t_on = np.sort(im[sel & on]); gaps = np.diff(t_on) * L_(D, t_on[:-1]) / math.pi
    r = np.minimum(gaps[:-1], gaps[1:]) / np.maximum(gaps[:-1], gaps[1:]) if len(gaps) > 2 else np.zeros(0)
    return dict(n_tot=n_tot, n_off=n_off, f=n_off / n_tot if n_tot else float("nan"),
                se=2 * math.sqrt(max(npar, 1)) / n_tot if n_tot else float("nan"), y=y, gaps=gaps, r=r, t_on=t_on,
                t_right=im[right], n1=int((sel & (re_ > 1.0)).sum()),
                strips={s: int((sel & (re_ > s)).sum()) for s in (0.6, 0.7, 0.8, 0.9, 1.0)})


def trend_f(D, Z, mm_fun, lo, hi, co="delta"):
    """P1b (b) / P7: OLS ważone 1/se² po blokach: co = 'delta' → Δ = f − f_RM (jak kod/z2_test_u.py); co = 'f' → sam odsetek f"""
    edges = np.arange(lo, hi + 1e-9, BLOK); bl = []
    for lo_, hi_ in zip(edges[:-1], edges[1:]):
        d_ = dane_band(D, Z, lo_, hi_)
        if d_["n_tot"] >= 20:
            m_ = mm_fun(lo_, hi_); bl.append(((lo_ + hi_) / 2, (d_["f"] - m_["f"]) if co == "delta" else d_["f"], d_["se"]))
    if len(bl) < 4: return None
    x = np.array([q[0] for q in bl]); yv = np.array([q[1] for q in bl]); w = 1 / np.array([q[2] for q in bl]) ** 2
    X = np.vstack([np.ones_like(x), x]).T; Wm = np.diag(w)
    beta = np.linalg.solve(X.T @ Wm @ X, X.T @ Wm @ yv); cov = np.linalg.inv(X.T @ Wm @ X)
    return dict(nbl=len(bl), slope=float(beta[1]), se=float(math.sqrt(cov[1, 1])), z=float(beta[1] / math.sqrt(cov[1, 1])),
                bloki=[float(q[1]) for q in bl])
# ---- koniec przepisanych funkcji ----


def bootstrap_blokowy(D, Z, lo, hi, blok, rng):
    """bootstrap po blokach szerokości blok (B §4): σ dla f, r, P(s<½), mediany y; NB losowań, generator na formę"""
    edges = np.arange(lo, hi + 1e-9, blok)
    if edges[-1] < hi - 1e-9: edges = np.append(edges, hi)
    dd = dane_band(D, Z, lo, hi)
    # r_i (odstępy i, i+1 → zera i, i+1, i+2) do bloku środkowego zera t_on[i+1]; odstęp i do bloku zera t_on[i]
    t_r = dd["t_on"][1:-1] if len(dd["r"]) else np.zeros(0); t_g = dd["t_on"][:-1]
    bl = []
    for lo_, hi_ in zip(edges[:-1], edges[1:]):
        s = (Z["im"] > lo_) & (Z["im"] <= hi_)
        bl.append(dict(ntot=int(s.sum()), noff=int((s & ~Z["on"]).sum()),
                       r=dd["r"][(t_r > lo_) & (t_r <= hi_)], g=dd["gaps"][(t_g > lo_) & (t_g <= hi_)],
                       y=dd["y"][(dd["t_right"] > lo_) & (dd["t_right"] <= hi_)]))
    vals = {k: [] for k in ("f", "r", "p_lt5", "y50")}
    for _ in range(NB):
        idx = rng.integers(0, len(bl), len(bl))
        ntot = sum(bl[i]["ntot"] for i in idx); noff = sum(bl[i]["noff"] for i in idx)
        r = np.concatenate([bl[i]["r"] for i in idx]); g = np.concatenate([bl[i]["g"] for i in idx]); y = np.concatenate([bl[i]["y"] for i in idx])
        vals["f"].append(noff / ntot if ntot else np.nan); vals["r"].append(r.mean() if len(r) else np.nan)
        vals["p_lt5"].append((g < 0.5).mean() if len(g) else np.nan); vals["y50"].append(np.median(y) if len(y) else np.nan)
    out = {}
    for k, v in vals.items():
        v = np.array(v, float); out[k] = float(np.nanstd(v)) if np.isfinite(v).sum() > 1 else float("nan")
    return out, len(bl)


def sigma_ac(r):
    """błąd średniej r z poprawką na autokorelację sąsiednich r_i (dzielą odstęp): σ_AC = σ_naiwne·√(1 + 2ρ₁ + 2ρ₂)"""
    n = len(r)
    if n < 10: return float("nan"), float("nan"), float("nan")
    x = r - r.mean(); v = float((x * x).sum() / n)
    rho = [float((x[:-k] * x[k:]).sum() / n / v) if v > 0 else 0.0 for k in (1, 2)]
    fac = max(1 + 2 * rho[0] + 2 * rho[1], 0.25)
    return float(math.sqrt(v / n) * math.sqrt(fac)), rho[0], rho[1]


def p_z(z):
    """p dwustronne z z; dla dużych |z| przez logsf (bez zerowania)"""
    if z != z: return float("nan"), float("nan")
    lp = math.log(2) + float(stats.norm.logsf(abs(z)))
    return math.exp(lp) if lp > -700 else 0.0, lp / math.log(10)


def p_str(p, lp=None):
    if p != p: return "nan"
    if p > 0: return "%.1e" % p
    return "1e%.0f" % lp if lp is not None else "0"


def holm(ps):
    """Holm (1979): skorygowane p dla listy p (NaN pomijane)"""
    idx = [i for i, p in enumerate(ps) if p == p]
    m = len(idx); out = [float("nan")] * len(ps)
    order = sorted(idx, key=lambda i: ps[i]); run = 0.0
    for k, i in enumerate(order):
        run = max(run, (m - k) * ps[i]); out[i] = min(1.0, run)
    return out


def stouffer(zs):
    zs = [z for z in zs if z == z]
    return (sum(zs) / math.sqrt(len(zs)), len(zs)) if zs else (float("nan"), 0)


def srednie(vals, sigs):
    """(średnia ważona 1/σ², jej σ, średnia nieważona, jej σ = √Σσ²/k)"""
    par = [(v, s) for v, s in zip(vals, sigs) if v == v and s == s and s > 0]
    if not par: return (float("nan"),) * 4
    w = np.array([1 / s ** 2 for _, s in par]); v = np.array([v for v, _ in par]); sg = np.array([s for _, s in par])
    return float((w * v).sum() / w.sum()), float(1 / math.sqrt(w.sum())), float(v.mean()), float(math.sqrt((sg ** 2).sum()) / len(par))


# ======================= 1. statystyki form =======================
FORMY = {}
for D in sorted(ZBIOR, key=lambda d: (list(ZBIORY).index(ZBIOR[d]), -d)):
    Z = wczytaj(D)
    if Z is None: continue
    dd = dane_band(D, Z, A, B_); mm = model_band(D, A, B_)
    if mm is not None: assert mm["h"] == H[D], (D, mm["h"], H[D])
    rng = np.random.default_rng([SEED, abs(D)])
    boot = {}; nbl = {}
    for w in (BLOK, BLOK / 2, BLOK / 4):
        boot[w], nbl[w] = bootstrap_blokowy(D, Z, A, B_, w, rng)
    s_ac, rho1, rho2 = sigma_ac(dd["r"])
    n_g = int(len(dd["gaps"])); p5 = float((dd["gaps"] < 0.5).mean()) if n_g else float("nan")
    F = dict(D=D, h=H[D], zbior=ZBIOR[D], n_tot=dd["n_tot"], n_off=dd["n_off"], n_par=dd["n_off"] // 2, n_gt1=dd["n1"], n0=Z["n0"],
             wynik_dziennik=Z["wynik"], n_tot_csv=int(len(Z["typ"])), n_on_csv=int(Z["on"].sum()), n_off_csv=int((~Z["on"]).sum()),
             parzystosc_ok=(dd["n_off"] % 2 == 0), cert_min=int(Z["cert"].min()), f=dd["f"], se_f=dd["se"], boot=boot, nbl=nbl,
             r=float(dd["r"].mean()) if len(dd["r"]) else float("nan"),
             se_r=float(dd["r"].std() / math.sqrt(len(dd["r"]))) if len(dd["r"]) > 1 else float("nan"), se_r_ac=s_ac, rho1=rho1, rho2=rho2,
             n_r=int(len(dd["r"])), n_gaps=n_g, p_lt5=p5, se_p5_binom=float(math.sqrt(max(p5 * (1 - p5), 1e-12) / n_g)) if n_g else float("nan"),
             E_s=float(dd["gaps"].mean()) if n_g else float("nan"),
             y_q=[float(q) for q in np.percentile(dd["y"], [25, 50, 75])] if len(dd["y"]) else [float("nan")] * 3, n_y=int(len(dd["y"])),
             strips=dd["strips"], m1=None)
    if mm is not None:
        F["m1"] = M1_PLIK[D]; F["f_RM"] = mm["f"]; F["r_RM"] = mm["r"]; F["p_lt5_RM"] = mm["s_lt5"]; F["y_med_RM"] = mm["y_med"]
        F["delta_f"] = dd["f"] - mm["f"]; F["z_f"] = F["delta_f"] / dd["se"]; F["p_f"], F["lp_f"] = p_z(F["z_f"])
        F["kappa"] = F["r"] - mm["r"]; F["z_r"] = F["kappa"] / F["se_r"] if F["se_r"] == F["se_r"] and F["se_r"] > 0 else float("nan")
        F["p_r"], F["lp_r"] = p_z(F["z_r"]); F["z_r_ac"] = F["kappa"] / s_ac if s_ac == s_ac and s_ac > 0 else float("nan")
        F["z_r_boot"] = F["kappa"] / boot[BLOK]["r"] if boot[BLOK]["r"] > 0 else float("nan")
        F["z_f_boot"] = F["delta_f"] / boot[BLOK]["f"] if boot[BLOK]["f"] > 0 else float("nan")
        F["d_p5"] = F["p_lt5"] - mm["s_lt5"]
        sig5 = [boot[w]["p_lt5"] for w in boot] + [F["se_p5_binom"]]; sig5 = [s for s in sig5 if s == s and s > 0]
        F["z_lt5"] = F["d_p5"] / boot[BLOK]["p_lt5"] if boot[BLOK]["p_lt5"] > 0 else float("nan")
        F["z_lt5_min"] = F["d_p5"] / max(sig5) if sig5 else float("nan")          # najostrożniejsze z (największa σ z bootstrapów i dwumianowej)
        if len(dd["y"]) >= 10 and mm["cdf"] is not None:
            ks = stats.kstest(dd["y"], mm["cdf"]); F["ks_D"] = float(ks.statistic); F["ks_p"] = float(ks.pvalue)
            F["ks_kier"] = "w prawo" if np.median(dd["y"]) > mm["y_med"] else "w lewo"
        F["trend"] = trend_f(D, Z, lambda lo, hi: model_band(D, lo, hi), A, B_, "delta")      # P1b (b): Δ = f − f_RM
        F["trend_f"] = trend_f(D, Z, lambda lo, hi: model_band(D, lo, hi), A, B_, "f")        # P7: sam odsetek f (1 − f = odsetek na prostej)
        if str(D) in BJ:                                     # P1a (M1-BJ) jak kod/z2_test_u.py
            sg = BJ["meta"]["sigmas"]; cp = BJ[str(D)]["cplus"]; cse = BJ[str(D)]["cplus_se"]; p1a = {}
            for s1 in (0.6, 0.7, 0.8, 0.9, 1.0):
                k = min(range(len(sg)), key=lambda i: abs(sg[i] - s1))
                exp_ = max(cp[k], 0.0) * (B_ - A); se_ = cse[k] * (B_ - A); n = dd["strips"][s1]
                p1a[s1] = dict(n=n, exp=exp_, se=se_, z=(n - exp_) / math.sqrt(max(exp_, 0.5) + se_ ** 2))
            F["p1a"] = p1a
    FORMY[D] = F

# kontrola 1: CSV wobec wiersza „# WYNIK” dziennika i parzystość par
for D, F in FORMY.items():
    if F["wynik_dziennik"] and (F["n_tot_csv"], F["n_on_csv"], F["n_off_csv"]) != F["wynik_dziennik"]:
        OSTRZEZENIA.append("D = %d: CSV (%d/%d/%d) niezgodny z wierszem WYNIK dziennika %s" % (D, F["n_tot_csv"], F["n_on_csv"], F["n_off_csv"], F["wynik_dziennik"]))
    if not F["parzystosc_ok"]: OSTRZEZENIA.append("D = %d: nieparzysta liczba zer poza prostą w paśmie (%d)" % (D, F["n_off"]))
    if F["n0"] is None: OSTRZEZENIA.append("D = %d: brak wiersza „# pasek … N_0” w dzienniku" % D)

# kontrola 2: odtworzenie out/z2_test_D<D>_T<T>.txt (kod/z2_test_u.py) — każda liczba wydruku, NaN = niezgodność
def blisko(a, b, tol):
    return a == a and b == b and abs(a - b) <= tol

KONTROLA = []
for D, F in FORMY.items():
    fn = "out/z2_test_D%d_T%d.txt" % (D, T)
    if F["m1"] is None: continue
    if not os.path.exists(fn): KONTROLA.append((D, fn, ["BRAK pliku z2_test"])); continue
    txt = open(fn, encoding="utf-8").read()
    mh = re.search(r"pasmo \(([0-9.]+), ([0-9.]+)\], bloki ([0-9.]+)", txt)
    if not mh or (float(mh.group(1)), float(mh.group(2)), float(mh.group(3))) != (A, B_, BLOK):
        KONTROLA.append((D, fn, ["POMINIĘTA: inne pasmo/bloki w pliku z2 (%s)" % (mh.group(0) if mh else "brak nagłówka")])); continue
    zle = []
    m = re.search(r"P1b: n_tot = (\d+), n_off = (\d+), f = ([0-9.]+) ± ([0-9.]+), f_RM = ([0-9.]+), Δ = ([+-][0-9.]+) \(z = ([+-][0-9.]+)\)", txt)
    if m:
        for nazwa, a_, b_, tol in (("n_tot", int(m.group(1)), F["n_tot"], 0.5), ("n_off", int(m.group(2)), F["n_off"], 0.5), ("f", float(m.group(3)), F["f"], 6e-5),
                                   ("se_f", float(m.group(4)), F["se_f"], 6e-5), ("f_RM", float(m.group(5)), F["f_RM"], 6e-5), ("z_f", float(m.group(7)), F["z_f"], 6e-3)):
            if not blisko(a_, b_, tol): zle.append("%s %s vs %s" % (nazwa, a_, b_))
    else: zle.append("BRAK wiersza P1b")
    mt = re.search(r"P1b trend: Δ po (\d+) blokach: nachylenie ([-+0-9.e]+) ± ([-+0-9.e]+) na jednostkę t \(z = ([+-][0-9.]+)\)", txt)
    if mt and F["trend"]:
        if int(mt.group(1)) != F["trend"]["nbl"] or not blisko(float(mt.group(4)), F["trend"]["z"], 6e-3) or not blisko(float(mt.group(2)), F["trend"]["slope"], abs(float(mt.group(2))) * 1e-2 + 1e-12):
            zle.append("trend %s/%s/%s vs %d/%.3e/%.2f" % (mt.group(1), mt.group(2), mt.group(4), F["trend"]["nbl"], F["trend"]["slope"], F["trend"]["z"]))
    elif mt or F["trend"]: zle.append("trend: wiersz w jednym źródle, brak w drugim")
    m2 = re.search(r"P2: n = (\d+), mediana y dane ([0-9.]+) vs model ([0-9.]+) \(([^)]*)\), KS D = ([0-9.]+), p = ([0-9.e+-]+)", txt)
    if m2 and "ks_p" in F:
        if int(m2.group(1)) != F["n_y"] or not blisko(float(m2.group(2)), F["y_q"][1], 6e-4) or not blisko(float(m2.group(3)), F["y_med_RM"], 6e-4) or m2.group(4) != F["ks_kier"] \
           or not blisko(float(m2.group(5)), F["ks_D"], 6e-4) or not blisko(math.log10(float(m2.group(6))), math.log10(F["ks_p"]), 0.02):
            zle.append("P2 %s vs n %d, med %.3f/%.3f, %s, D %.3f, p %.2e" % (m2.group(0)[:60], F["n_y"], F["y_q"][1], F["y_med_RM"], F["ks_kier"], F["ks_D"], F["ks_p"]))
    elif m2 or "ks_p" in F: zle.append("P2: wiersz w jednym źródle, brak w drugim")
    m4 = re.search(r"P4: r = ([0-9.]+) ± ([0-9.]+) vs r_RM = ([0-9.]+) \(z = ([+-][0-9.]+)\)[^;]*; P\(s<½\) = ([0-9.]+) vs ([0-9.]+); E s = ([0-9.]+)", txt)
    if m4:
        for nazwa, a_, b_, tol in (("r", float(m4.group(1)), F["r"], 6e-5), ("se_r", float(m4.group(2)), F["se_r"], 6e-5), ("r_RM", float(m4.group(3)), F["r_RM"], 6e-5),
                                   ("z_r", float(m4.group(4)), F["z_r"], 6e-3), ("P(s<½)", float(m4.group(5)), F["p_lt5"], 6e-5), ("P(s<½)_RM", float(m4.group(6)), F["p_lt5_RM"], 6e-5),
                                   ("E s", float(m4.group(7)), F["E_s"], 6e-4)):
            if not blisko(a_, b_, tol): zle.append("%s %s vs %s" % (nazwa, a_, b_))
    else: zle.append("BRAK wiersza P4")
    ma = re.findall(r"Re>([0-9.]+): (\d+) vs ([0-9.]+)±([0-9.]+) \(z = ([+-][0-9.]+)\)", txt)
    if ma and "p1a" in F:
        for s1, n, ex, se, z in ma:
            q = F["p1a"][float(s1)]
            if int(n) != q["n"] or not blisko(float(ex), q["exp"], 0.06) or not blisko(float(se), q["se"], 0.06) or not blisko(float(z), q["z"], 0.06):
                zle.append("P1a Re>%s: %s/%s/%s/%s vs %d/%.1f/%.1f/%.1f" % (s1, n, ex, se, z, q["n"], q["exp"], q["se"], q["z"]))
    elif ma or "p1a" in F: zle.append("P1a: wiersz w jednym źródle, brak w drugim")
    KONTROLA.append((D, fn, zle))

# ======================= 2. agregacje =======================
def formy(zb=None, h=None, warunek=None):
    return [F for F in FORMY.values() if (zb is None or F["zbior"] in (zb if isinstance(zb, (list, tuple)) else [zb])) and (h is None or F["h"] == h) and (warunek is None or warunek(F))]

AGR = {}
for zb in ("eksploracyjny", "potwierdzajacy", "P9"):
    for h in sorted({F["h"] for F in formy(zb)}):
        fs = [F for F in formy(zb, h) if F["m1"]]
        if not fs: continue
        Zs, k = stouffer([F["z_r"] for F in fs]); Zac, _ = stouffer([F["z_r_ac"] for F in fs])
        kw, sw, ku, su = srednie([F["kappa"] for F in fs], [F["se_r"] for F in fs])
        AGR[("kappa", zb, h)] = dict(k=k, formy=[F["D"] for F in fs], stouffer=Zs, stouffer_ac=Zac, kappa_w=kw, sigma_w=sw, kappa_u=ku, sigma_u=su)
for h in (2, 4):
    fs = [F for F in formy(("eksploracyjny", "potwierdzajacy"), h) if F["m1"]]
    if fs:
        Zs, k = stouffer([F["z_r"] for F in fs]); Zac, _ = stouffer([F["z_r_ac"] for F in fs])
        kw, sw, ku, su = srednie([F["kappa"] for F in fs], [F["se_r"] for F in fs])
        AGR[("kappa", "trening (post hoc)", h)] = dict(k=k, formy=[F["D"] for F in fs], stouffer=Zs, stouffer_ac=Zac, kappa_w=kw, sigma_w=sw, kappa_u=ku, sigma_u=su)
# Holm w rodzinach (α = 0.0027 dwustronne); rodzina = jedno pytanie × formy zbioru z rejestracji; rodziny informacyjne oznaczone
RODZINY = {
    "P1b Δf (trening, opisowe — informacyjna)": [(F["D"], F["p_f"]) for F in formy(("eksploracyjny", "potwierdzajacy")) if F["m1"]],
    "P2 KS (potwierdzajacy h = 2; rejestracja: Bonferroni formy × pasma)": [(F["D"], F.get("ks_p", float("nan"))) for F in formy("potwierdzajacy", 2)],
    "P2 KS (trening, 9 form — informacyjna)": [(F["D"], F.get("ks_p", float("nan"))) for F in formy(("eksploracyjny", "potwierdzajacy"))],
    "P4 κ (potwierdzajacy h = 2)": [(F["D"], F["p_r"]) for F in formy("potwierdzajacy", 2)],
    "P4/P9 κ (wszystkie formy z modelem — informacyjna)": [(F["D"], F["p_r"]) for F in FORMY.values() if F["m1"]],
    "P9 κ (nowa próbka)": [(F["D"], F["p_r"]) for F in formy("P9")],
}
HOLM = {}
for nazwa, lst in RODZINY.items():
    ps = [p for _, p in lst]; adj = holm(ps)
    HOLM[nazwa] = [(D, p, q) for (D, p), q in zip(lst, adj)]
BONF_P2 = {}
nP2 = len(formy("potwierdzajacy", 2)) * 2                   # formy × 2 pasma (rejestracja P2; pasmo (10³, 10⁴] jeszcze bez danych)
for F in formy("potwierdzajacy", 2):
    if "ks_p" in F: BONF_P2[F["D"]] = min(1.0, F["ks_p"] * nP2)

# ======================= 3. P3, Z6b, M2/M2' z gotowych plików =======================
P3 = {}
for D in FORMY:
    fn = "out/p3_D%d_T%d.txt" % (D, T)
    if not os.path.exists(fn): continue
    txt = open(fn, encoding="utf-8").read()
    m = re.search(r"# zera poza prostą\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
    ml = re.search(r"# punkty losowe\s+(\d+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
    mm_ = re.search(r"# model M1-RM[^\n]*mediana d ([0-9.]+), P\(d>0\.5\) ([0-9.]+)", txt)
    mk = re.search(r"D_KS = ([0-9.]+), n = (\d+), p ≈ ([0-9.e+-]+)", txt)
    mp = re.search(r"t ∈ \(([0-9.]+), ([0-9.]+)\)", txt)
    if not m: OSTRZEZENIA.append("P3: plik %s bez wiersza „zera poza prostą”" % fn); continue
    if mp and (float(mp.group(1)), float(mp.group(2))) != (A, B_): OSTRZEZENIA.append("P3: %s liczone w paśmie (%s, %s), nie (%g, %g) — pominięte" % (fn, mp.group(1), mp.group(2), A, B_)); continue
    P3[D] = dict(n=int(m.group(1)), med=float(m.group(2)), p_gt5=float(m.group(4)), los_med=float(ml.group(2)) if ml else float("nan"),
                 los_gt5=float(ml.group(4)) if ml else float("nan"), mod_med=float(mm_.group(1)) if mm_ else float("nan"),
                 mod_gt5=float(mm_.group(2)) if mm_ else float("nan"), ks_p=float(mk.group(3)) if mk else float("nan"), zbior=ZBIOR[D])
Z6B = {}
if os.path.exists("out/z6b_heurystyka.json"):
    zj = json.load(open("out/z6b_heurystyka.json", encoding="utf-8")).get("szkielet", {})
    for k, v in zj.items():
        try:
            D = int(k)
            if v and v.get("t1") is not None and v.get("d_lt025") is not None and v.get("t_off_1") is not None:
                Z6B[D] = dict(h=H.get(D), r_skel=float(v["r_skel"]), r_dane=float(v["r_dane"]), p_lt25=float(v["d_lt025"]), z_cos=float(v["z_cos"]), t1=float(v["t1"]),
                              okno=float(v["okno"]), t_off1=float(v["t_off_1"]), n_lt=int(v["n_off_below_t1"]), zrodlo="json")
        except (ValueError, TypeError, KeyError): OSTRZEZENIA.append("Z6b: wpis %s w z6b_heurystyka.json nieczytelny" % k)
if os.path.exists("out/z6b_szkielet.txt"):            # wpisy z trybu `szkielet` (2 cyfry) dla form spoza JSON; ostatni wpis formy
    for l in open("out/z6b_szkielet.txt", encoding="utf-8"):
        if l.startswith("#") or not l.strip(): continue
        p = l.replace("|", " ").split()
        try:
            D = int(p[0])
            if len(p) >= 18 and D not in Z6B:
                t1 = float(p[15]); Z6B[D] = dict(h=int(p[1]), r_skel=float(p[5]), r_dane=float(p[6]), p_lt25=float(p[10]), z_cos=float(p[12]), t1=t1, okno=2 * t1 ** (1 / 3),
                                                 t_off1=float(p[16]), n_lt=int(p[17]), zrodlo="txt (2 cyfry)")
        except (ValueError, IndexError): OSTRZEZENIA.append("Z6b: wiersz nieczytelny w z6b_szkielet.txt: %s" % l.strip()[:60])
for D, v in Z6B.items():                                # walidacja wobec własnych liczb (h, r_dane)
    if D in FORMY and (v["h"] != FORMY[D]["h"] or abs(v["r_dane"] - FORMY[D]["r"]) > 2e-3):
        OSTRZEZENIA.append("Z6b: D = %d: h/r_dane (%s/%.4f) niezgodne z narzędziem (%d/%.4f)" % (D, v["h"], v["r_dane"], FORMY[D]["h"], FORMY[D]["r"]))
M2 = {}
for fn in sorted(glob.glob("out/m2_porownanie_D*_T*.txt")):
    m = re.search(r"m2_porownanie_D(-\d+)_T(\d+)(_sur2)?\.txt$", fn)
    if not m or int(m.group(2)) != T: continue
    D = int(m.group(1)); tryb = "M2'" if m.group(3) else "M2"; txt = open(fn, encoding="utf-8").read()
    mr = re.search(r"# Z_sur razem \((\d+) losowań\): N_tot (\d+), N_off (\d+), f = ([0-9.]+), y q25/q50/q75 = [^,]*, r = ([0-9.]+), P\(Re>1\) = ([0-9.]+)", txt)
    if not mr: continue
    los = re.findall(r"# Z_sur s=(\d+) [^\n]*cert min (\d+); (CERTYFIKAT ZAMKNIETY|BEZ CERTYFIKATU)", txt)
    k_cert = sum(1 for s, cm, st in los if cm == "1" and st == "CERTYFIKAT ZAMKNIETY")
    rec = dict(D=D, tryb=tryb, k=int(mr.group(1)), k_cert=k_cert, n_tot=int(mr.group(2)), f=float(mr.group(4)), r=float(mr.group(5)), p1=float(mr.group(6)), plik=fn)
    wz = "_sur2_*_zeros.csv" if tryb == "M2'" else "_sur*_zeros.csv"
    csvs = [c for c in glob.glob("out/zq_cert_D%d_T%d%s" % (D, T, wz)) if (tryb == "M2'") == ("_sur2_" in c)]
    if csvs and max(os.path.getmtime(c) for c in csvs) > os.path.getmtime(fn): rec["nieaktualny"] = True; OSTRZEZENIA.append("%s starszy niż CSV losowań — uruchomić kod/m2_porownaj.py" % fn)
    if k_cert != rec["k"]: OSTRZEZENIA.append("%s: %d z %d losowań bez certyfikatu" % (fn, rec["k"] - k_cert, rec["k"]))
    for nm, key in (("r", "r"), ("f_pas", "fpas"), ("P\\(Re>1\\)", "p1"), ("f", "f")):
        mz = re.search(r"#   %s\s+Z_Q ([0-9.]+), Z_sur ([0-9.]+) \(losowania: [^)]*\), różnica ([+-][0-9.]+), σ ([0-9.]+), z = ([+-][0-9.]+|nan)" % nm, txt)
        if mz: rec[key + "_Q"] = float(mz.group(1)); rec[key + "_sur"] = float(mz.group(2)); rec[key + "_diff"] = float(mz.group(3)); rec[key + "_sig"] = float(mz.group(4)); rec[key + "_z"] = float(mz.group(5)) if mz.group(5) != "nan" else float("nan")
    if D in FORMY and FORMY[D]["m1"]: rec["kappa_sur"] = rec["r"] - FORMY[D]["r_RM"]; rec["kappa"] = FORMY[D]["kappa"]
    M2[(D, tryb)] = rec


def cert_T4(D):
    dz = "out/zq_cert_D%d_T10000.txt" % D
    return os.path.exists(dz) and os.path.exists("out/zq_cert_D%d_T10000_zeros.csv" % D) and "CERTYFIKAT ZAMKNIETY" in open(dz, encoding="utf-8", errors="replace").read()

T4_GOTOWE = [D for D in (-20, -24, -84) if cert_T4(D)]
CZEKA_T4 = "CZEKA (T = 10⁴ z certyfikatem tylko dla %s; analiza pasma (10³, 10⁴]: out/z7_tabele_a1000_b10000.txt; brak −84 i form potwierdzających ⇒ BEZ ROZSTRZYGNIĘCIA)" % (" ".join(str(D) for D in T4_GOTOWE) if T4_GOTOWE else "0/3 form")

# ======================= 4. stan werdyktów (rejestracja B §3; klauzula po klauzuli) =======================
W = []
def stan(test, s, opis): W.append(dict(test=test, stan=s, opis=opis))
def lista(x): return " ".join(str(d) for d in x) if x else "żadna"

pot2 = formy("potwierdzajacy", 2); pot = formy("potwierdzajacy"); p9 = formy("P9")
PUSTO = "BRAK DANYCH (zbiór potwierdzający bez certyfikatów)"
# --- P1a, P1b (D2: test/opis; U przy T = 10⁴) ---
stan("P1a U (α ≠ 1 lub β ≠ 0 poza 3σ na ≥ 3 formach; wymaga N_off(T) do T = 10⁴)", CZEKA_T4, "w (10², 10³] tylko liczby M1-BJ w T5 (test/opis, D2)")
stan("P1b (opisowe, D2; (b) trend Δ = f − f_RM po blokach)", "OPIS", ("Δ i z w T1; trend Δ: " + "; ".join("%d: z = %+.2f" % (F["D"], F["trend"]["z"]) for F in pot if F.get("trend"))) if pot else PUSTO)
# --- P2: (a) KS po Bonferronim, (b) stabilizacja kwartyli między pasmami, (c) |D| ≥ 120 mediana y malejąca z T ---
kier = {}
for F in pot2:
    if F["D"] in BONF_P2 and BONF_P2[F["D"]] < 1e-3: kier.setdefault(F["ks_kier"], []).append(F["D"])
stan("P2 U (a): KS p < 10⁻³ po Bonferronim m = %d na ≥ 3 formach h = 2 potwierdzających, ten sam kierunek" % nP2,
     PUSTO if not pot2 else ("SPEŁNIONE" if any(len(v) >= 3 for v in kier.values()) else "NIESPEŁNIONE dotąd (pasmo (10², 10³]; m rośnie o pasmo (10³, 10⁴])"),
     "istotne po korekcie: %s; surowe p: %s" % (kier or "żadna", ", ".join("%d: %s (%s)" % (F["D"], p_str(F.get("ks_p", float("nan"))), F.get("ks_kier", "-")) for F in pot2)))
stan("P2 U (b): kwartyle y różne między (10², 10³] i (10³, 10⁴] poza 3σ (bootstrap) przy modelu stałym", CZEKA_T4, "kwartyle (10², 10³] w T1")
stan("P2 U (c): dla |D| ≥ 120 mediana y malejąca z T poza 3σ", CZEKA_T4, "mediany (10², 10³]: " + ", ".join("%d: %.2f (model %.2f)" % (F["D"], F["y_q"][1], F["y_med_RM"]) for F in pot if -F["D"] >= 120))
# --- P4: trzy klauzule ---
pl = [F["D"] for F in pot2 if F["z_r"] > 3]; mi = [F["D"] for F in pot2 if F["z_r"] < -3]
pl_ac = [F["D"] for F in pot2 if F["z_r_ac"] > 3]; mi_ac = [F["D"] for F in pot2 if F["z_r_ac"] < -3]
lt5 = [F for F in pot if F.get("z_lt5_min", 0) == F.get("z_lt5_min", 0) and abs(F.get("z_lt5_min", 0)) > 3]
lt5_g = [F for F in pot if F.get("z_lt5", 0) == F.get("z_lt5", 0) and abs(F.get("z_lt5", 0)) > 3 and F not in lt5]
kl_r = len(pl) >= 3 or len(mi) >= 3
stan("P4 U klauzula r: |r − r_RM| > 3σ_z2 w tym samym kierunku na ≥ 3 formach h = 2 potwierdzających",
     PUSTO if not pot2 else ("SPEŁNIONE" if kl_r else "NIESPEŁNIONE dotąd (%d form h = 2 potwierdzających z certyfikatem)" % len(pot2)),
     "wyżej: %s, niżej: %s (z σ_AC: wyżej %s, niżej %s); Holm w rodzinie P4 h = 2: %s" % (lista(pl), lista(mi), lista(pl_ac), lista(mi_ac), ", ".join("%d: %s" % (D, p_str(q)) for D, p, q in HOLM["P4 κ (potwierdzajacy h = 2)"])))
stan("P4 U klauzula P(s<½): poza 3σ (bootstrap po blokach) — rejestracja bez liczby form; tu: |z| > 3 przy NAJWIĘKSZEJ z σ (bloki %g/%g/%g, dwumianowa)" % (BLOK, BLOK / 2, BLOK / 4),
     PUSTO if not pot else ("SPEŁNIONE przez: %s" % lista([F["D"] for F in lt5]) if lt5 else "NIESPEŁNIONE dotąd"),
     "; ".join("%d: %.4f vs RM %.4f (z: bloki %+.1f/%+.1f/%+.1f, dwumianowe %+.1f)" % (F["D"], F["p_lt5"], F["p_lt5_RM"], F["d_p5"] / F["boot"][BLOK]["p_lt5"], F["d_p5"] / F["boot"][BLOK / 2]["p_lt5"], F["d_p5"] / F["boot"][BLOK / 4]["p_lt5"], F["d_p5"] / F["se_p5_binom"]) for F in pot)
     + ("; tylko przy bloku %g poza 3σ (niewiążące): %s" % (BLOK, lista([F["D"] for F in lt5_g])) if lt5_g else ""))
stan("P4 U klauzula T: dla |D| ≥ 120 r malejące z T poza 3σ", CZEKA_T4, "")
# --- P3: zbiór potwierdzający (eksploracyjne tylko opis w T6); klauzula KS: formy h = 2 z modelem w p3 ---
p3pot = {D: v for D, v in P3.items() if v["zbior"] == "potwierdzajacy"}
p3a = [D for D, v in p3pot.items() if v["p_gt5"] > 0.10]; p3b = [D for D, v in p3pot.items() if v["ks_p"] == v["ks_p"] and v["ks_p"] < 1e-3]
stan("P3 U: udział zer poza prostą z d > ½ powyżej 0.10 na ≥ 3 formach potwierdzających, albo KS d wobec modelu p < 10⁻³ na ≥ 3 formach (h = 2 z modelem)",
     "BRAK DANYCH (brak out/p3_* dla zbioru potwierdzającego)" if not p3pot else ("SPEŁNIONE" if (len(p3a) >= 3 or len(p3b) >= 3) else "NIESPEŁNIONE dotąd (%d form potwierdzających z P3)" % len(p3pot)),
     "P(d>½) > 0.1: %s; KS p < 1e-3: %s; formy potwierdzające z P3: %s (eksploracyjne w T6 tylko opisowo)" % (lista(p3a), lista(p3b), lista(sorted(p3pot, reverse=True))))
# --- P7 (rejestracja: pasmo (10³, 10⁴]) ---
ros = [F["D"] for F in pot if F.get("trend_f") and F["trend_f"]["z"] < -3]        # f malejące = odsetek na prostej rosnący
nis = [F["D"] for F in pot if F["f"] > F["f_RM"] + 0.05]                           # odsetek na prostej < 1 − f_RM − 0.05
stan("P7 U (a): odsetek na prostej rosnący z T poza 3σ na ≥ 3 formach w (10³, 10⁴]", CZEKA_T4,
     "opisowo w (10², 10³] (nachylenie samego f, OLS po blokach): formy z f malejącym poza 3σ: %s; z: %s" % (lista(ros), ", ".join("%d: %+.2f" % (F["D"], F["trend_f"]["z"]) for F in pot if F.get("trend_f"))))
stan("P7 U (b): odsetek na prostej poniżej 1 − f_RM − 0.05 (w (10³, 10⁴])", CZEKA_T4, "opisowo w (10², 10³]: formy potwierdzające z f > f_RM + 0.05: %s" % lista(nis))
# --- P9 ---
h2 = [F for F in p9 if F["h"] == 2]; h4 = [F for F in p9 if F["h"] == 4]; h8 = [F for F in p9 if F["h"] == 8]; h16 = [F for F in p9 if F["h"] == 16]
stan("P9 (1) h = 8: κ > +0.05 i r > 0.600 na OBU formach −420, −660", "CZEKA (%d/2 form)" % len(h8) if len(h8) < 2 else ("SPEŁNIONE" if all(F["kappa"] > 0.05 and F["r"] > 0.6 for F in h8) else "NIESPEŁNIONE"),
     "; ".join("%d: κ = %+.4f ± %.4f, r = %.4f" % (F["D"], F["kappa"], F["se_r"], F["r"]) for F in h8) or "brak danych")
r840 = FORMY[-840]["r"] if -840 in FORMY else float("nan"); s840 = FORMY[-840]["se_r"] if -840 in FORMY else float("nan")
stan("P9 (2) h = 16: κ(−5460) > κ(−420), κ(−660) oraz r(−5460) > r(−840) = %.4f" % r840,
     "CZEKA" if not h16 or len(h8) < 2 else ("SPEŁNIONE" if (h16[0]["kappa"] > max(F["kappa"] for F in h8) and h16[0]["r"] > r840) else "NIESPEŁNIONE"),
     "−5460: %s" % ("κ = %+.4f, r = %.4f" % (h16[0]["kappa"], h16[0]["r"]) if h16 else "brak danych"))
a3 = AGR.get(("kappa", "P9", 2))
stan("P9 (3) h = 2: κ > 0 łącznie (Stouffer z 5 form ≥ 3), wielkość 0.015 ± 0.010 (tj. κ̄ ∈ [0.005, 0.025])",
     "CZEKA (%d/5 form)" % len(h2) if len(h2) < 5 else ("SPEŁNIONE" if a3["stouffer"] >= 3 and 0.005 <= a3["kappa_u"] <= 0.025 else ("NIESPEŁNIONE" if a3["stouffer"] < 3 else "Stouffer ≥ 3, ale wielkość poza [0.005, 0.025]")),
     ("Stouffer = %+.2f (σ_z2) / %+.2f (σ_AC) z %d form; κ̄ nieważone %+.4f ± %.4f, ważone %+.4f ± %.4f" % (a3["stouffer"], a3["stouffer_ac"], a3["k"], a3["kappa_u"], a3["sigma_u"], a3["kappa_w"], a3["sigma_w"])) if a3 else "brak danych")
a4 = AGR.get(("kappa", "P9", 4))
stan("P9 (4) h = 4: κ łącznie w [−0.01, +0.03] (średnia nieważona jak w liczbach rejestracji; ważona obok)",
     "CZEKA (%d/4 form)" % len(h4) if len(h4) < 4 else ("SPEŁNIONE" if -0.01 <= a4["kappa_u"] <= 0.03 else "NIESPEŁNIONE"),
     ("κ̄ nieważone %+.4f ± %.4f, ważone %+.4f ± %.4f (%d form)" % (a4["kappa_u"], a4["sigma_u"], a4["kappa_w"], a4["sigma_w"], a4["k"])) if a4 else "brak danych")
stan("P9 (5) zależność od |D| przy ustalonym h — tylko opis", "OPIS", "tabela T2")
stan("P9 (6) trwałość: κ(10³, 10⁴] ≥ κ(10², 10³] − 3σ dla −20, −24, −84", CZEKA_T4, "κ(%g, %g]: " % (A, B_) + ", ".join("%d: %+.4f ± %.4f" % (F["D"], F["kappa"], F["se_r"]) for F in formy("eksploracyjny")))
dec = [-148, -228, -840]
for tr, nazwa in (("M2", "P9 (7) mechanizm M2 (Z_sur) na zbiorze decyzyjnym −148, −228, −840 (5 losowań z certyfikatem każda)"),
                  ("M2'", "P9 (7′) mechanizm M2′ (surogat zachowujący szkielet) na zbiorze decyzyjnym")):
    got = {D: M2.get((D, tr)) for D in dec}
    pelne = [D for D in dec if got[D] and got[D]["k_cert"] == 5 and got[D]["k"] == 5 and not got[D].get("nieaktualny")]
    stan(nazwa, "DO WERDYKTU (reguła %s)" % ("(7)" if tr == "M2" else "(7′)") if len(pelne) == 3 else "CZEKA (kompletne z certyfikatem: %s)" % lista(pelne),
         "; ".join("%d: κ_sur = %+.4f (k = %d, z certyfikatem %d) wobec κ = %+.4f" % (D, v["kappa_sur"], v["k"], v["k_cert"], v["kappa"]) for (D, t_), v in M2.items() if t_ == tr and "kappa_sur" in v) or "brak")
u1 = [F["D"] for F in h2 if F["r"] <= F["r_RM"]]; u2 = [F["D"] for F in p9 if F["h"] >= 8 and F["kappa"] <= 0]
u3 = bool(h16) and r840 == r840 and (h16[0]["r"] - r840) / math.sqrt(h16[0]["se_r"] ** 2 + s840 ** 2) < -3
stan("P9 U: r ≤ r_RM na ≥ 2 formach h = 2 nowej próbki, ALBO κ ≤ 0 na formie h ≥ 8, ALBO r(−5460) < r(−840) poza 3σ (σ² = σ₁² + σ₂²)",
     "SPEŁNIONE (nieoczekiwane)" if (len(u1) >= 2 or u2 or u3) else "NIESPEŁNIONE dotąd (%d/12 form)" % len(p9), "r ≤ r_RM: %s; κ ≤ 0 (h ≥ 8): %s; −5460: %s" % (lista(u1), lista(u2), "czeka" if not h16 else ("tak" if u3 else "nie")))
# --- Z6b (rejestracja 24.10; P9 bez −35) ---
z6p9 = {D: v for D, v in Z6B.items() if ZBIOR.get(D) == "P9" and D != -35}
z6b1 = {D: (v["n_lt"] == 0 and abs(v["t_off1"] - v["t1"]) <= v["okno"]) for D, v in z6p9.items()}
nie1 = [D for D, ok in z6b1.items() if not ok]
stan("Z6b-1: dla każdej z 11 form P9 (bez −35) n_< = 0 i t_off,1 ∈ [t₁ − 2t₁^{1/3}, t₁ + 2t₁^{1/3}]; U(Z6b) gdy niespełnione na ≥ 2 formach",
     "BRAK DANYCH" if not z6p9 else ("U(Z6b) SPEŁNIONE (nieoczekiwane)" if len(nie1) >= 2 else ("NIESPEŁNIONE na 1 formie (U od 2); ocenione %d/11" % len(z6p9) if nie1 else "SPEŁNIONE na %d/11 ocenionych" % len(z6p9))),
     "niespełnione: %s; ocenione: %s" % (lista(nie1), lista(sorted(z6p9, reverse=True))))
fsD = [F for F in FORMY.values() if F["m1"] and F["h"] >= 2]
pz = [(math.log(-D), Z6B[D]["p_lt25"]) for D in Z6B if D in FORMY]
rho_f = float(stats.spearmanr([math.log(-F["D"]) for F in fsD], [F["f"] for F in fsD]).statistic) if len(fsD) >= 5 else float("nan")
rho_p = float(stats.spearmanr([x for x, _ in pz], [y for _, y in pz]).statistic) if len(pz) >= 5 else float("nan")
stan("Z6b-2: Spearman f ~ log|D| ≤ −0.7 i P(d<¼) ~ log|D| ≥ +0.7 na 21 formach (U(Z6b) gdy |ρ| < 0.5)",
     "CZEKA (f: %d/21 form, P(d<¼): %d/21)" % (len(fsD), len(pz)) if (len(fsD) < 21 or len(pz) < 21) else ("SPEŁNIONE" if rho_f <= -0.7 and rho_p >= 0.7 else ("U(Z6b) SPEŁNIONE (|ρ| < 0.5)" if (abs(rho_f) < 0.5 or abs(rho_p) < 0.5) else "NIESPEŁNIONE (przewidywanie nietrafione, 0.5 ≤ |ρ| < 0.7)")),
     "dotąd ρ_f = %+.3f (%d form), ρ_P(d<¼) = %+.3f (%d form; źródła: %s)" % (rho_f, len(fsD), rho_p, len(pz), ", ".join(sorted({v["zrodlo"] for v in Z6B.values()})) or "-"))
stan("Z6b-3 (wartości orientacyjne f, r, P(d<¼) — nie progi)", "OPIS", "T2/T8")
zc = [Z6B[D]["z_cos"] for D in z6p9 if Z6B[D]["t1"] >= 30]
Zc, kc = stouffer(zc)
stan("Z6b-4: z_cos > 0 łącznie (Stouffer ≥ 2) na formach P9 z t₁ ≥ 30 (10 form)", "CZEKA (%d/10 form)" % kc if kc < 10 else ("SPEŁNIONE" if Zc >= 2 else "NIESPEŁNIONE"), "dotąd Stouffer %+.2f z %d form" % (Zc, kc) if kc else "brak danych")
stan("Z6b-5′: P(d<¼) w (100, 300] > w (300, 1000] dla −280, −420, −660, −5460 (U gdy niespełnione na ≥ 2 z 4)", "CZEKA (wymaga `python kod/z6b_heurystyka.py szkielet D` w dwóch pasmach po odbiorze form)", "")
stan("U(Z6b) pozostałe klauzule: −5460 z ≥ 2 parami poza prostą w (0, 220); P(d<¼) < 0.80 dla −660 lub −5460", "CZEKA (nie liczone przez to narzędzie; certyfikaty −5460 i −660 istnieją, ocena ręczna w Z8_rekopis.md i artykule)", "")
stan("P5, P6, P8 (inne T, inne pliki: T = 400 / PARI / formy abc)", "POZA NARZĘDZIEM", "odbiór w K5/K11 osobno; wpis B §9")

# ======================= 5. wypis =======================
out = []
out.append("# Z7 — tabele analizy P1–P9 (K9 część 1); kod/z7_analiza.py, %s; pasmo (%g, %g], bloki %g (bootstrap także %g i %g), NB = %d (ziarno %d na formę), T = %d" % (
    time.strftime("%Y-%m-%d %H:%M"), A, B_, BLOK, BLOK / 2, BLOK / 4, NB, SEED, T))
out.append("# NUMERYCZNE z certyfikatem Arb w prostokącie; bez sprawdzenia przez człowieka. KONWENCJA zliczania (ULTRAPLAN §9.2): " + KONWENCJA + ".")
out.append("#   model: M1-RM (out/m1_rm.json dla treningu, out/m1_rm_P9.json dla P9; agregacja po paśmie jak kod/z2_test_u.py); M1-BJ (out/m1_jensen.json) dla P1a;")
out.append("#   σ_z2 = błąd jak w kod/z2_test_u.py i w liczbach rejestracji (f: 2√n_par/n_tot; r: std/√n, BEZ poprawki na autokorelację sąsiednich r_i); σ_AC = σ_z2·√(1 + 2ρ₁ + 2ρ₂) (r_i dzielą odstęp);")
out.append("#   σ_boot = bootstrap po blokach (B §4; 9 bloków po 100 ma szum ok. ±25 %%, stąd także bloki %g i %g); z liczone z σ_z2 (jak rejestracja P9), z_AC i z_boot jako czułość." % (BLOK / 2, BLOK / 4))
out.append("#   python %s, numpy %s, scipy %s" % (platform.python_version(), np.__version__, scipy.__version__))
out.append("# formy z certyfikatem T = %d: %d (%s); brak: %s" % (T, len(FORMY), " ".join(str(D) for D in FORMY), " ".join(str(D) for D in ZBIOR if D not in FORMY)))
out.append("# zbiory (B §3 ZAMROŻENIE 15.10, P9 20.10): " + "; ".join("%s: %s" % (z, " ".join(str(D) for D in l)) for z, l in ZBIORY.items()) +
           "; role: eksploracyjny = kalibracja (nigdy test), potwierdzający = próbka spoza treningu dla P1a/P2/P3/P4 (P1b/P7 test/opis, D2), P9 = tylko r (f, y opisowo)")
out.append("")
out.append("## KONTROLA 1 (CSV wobec dziennika: N_tot/N_on/N_off = wiersz „# WYNIK”, parzystość par, N_0 z paska) i KONTROLA 2 (odtworzenie kod/z2_test_u.py → out/z2_test_D<D>_T%d.txt:" % T)
out.append("##   n_tot, n_off, f, σ_f, f_RM, z_f, trend Δ, P2 (n, mediany, kierunek, KS D, p), r, σ_r, r_RM, z_r, P(s<½) dane/model, E s, P1a)")
for D, fn, zle in KONTROLA:
    out.append("#   %-6d %s: %s" % (D, fn, "ZGODNE" if not zle else ("NIEZGODNE: " if not zle[0].startswith("POMINIĘTA") else "") + "; ".join(zle)))
nz = sum(1 for _, _, z in KONTROLA if z and not z[0].startswith("POMINIĘTA"))
out.append("#   razem: %d form sprawdzonych, %d niezgodnych; kontrola 1: %s" % (len(KONTROLA), nz, "OK (%d form)" % len(FORMY) if not [o for o in OSTRZEZENIA if "WYNIK" in o or "nieparzyst" in o] else "patrz OSTRZEŻENIA"))
if OSTRZEZENIA:
    out.append("## OSTRZEŻENIA (%d):" % len(OSTRZEZENIA))
    for o in OSTRZEZENIA: out.append("#   " + o)
out.append("")
out.append("## T1. Formy: zliczenia i odsetek poza prostą (P1b/P7 opisowe; Δ = f − f_RM; trend Δ (P1b (b)) i trend f (P7) = nachylenie po blokach w jednostkach σ)")
out.append("# D      h  zbiór          N_tot N_off n_par Re>1 N_0 | f       σ_z2   σ_boot(%g/%g/%g)     | f_RM    Δ        z_z2   z_boot | tr.Δ z  tr.f z | y q25/q50/q75 (n)       y_RM" % (BLOK, BLOK / 2, BLOK / 4))
for F in FORMY.values():
    bb = "%.4f/%.4f/%.4f" % tuple(F["boot"][w]["f"] for w in (BLOK, BLOK / 2, BLOK / 4))
    if F["m1"]:
        out.append("%-6d %2d %-14s %5d %5d %5d %4d %3s | %.4f  %.4f %s | %.4f  %+.4f  %+6.2f %+6.2f | %+6.2f  %+6.2f | %.2f/%.2f/%.2f (%3d)  %.2f" % (
            F["D"], F["h"], F["zbior"], F["n_tot"], F["n_off"], F["n_par"], F["n_gt1"], str(F["n0"]) if F["n0"] is not None else "?", F["f"], F["se_f"], bb, F["f_RM"], F["delta_f"], F["z_f"], F["z_f_boot"],
            F["trend"]["z"] if F["trend"] else float("nan"), F["trend_f"]["z"] if F["trend_f"] else float("nan"), F["y_q"][0], F["y_q"][1], F["y_q"][2], F["n_y"], F["y_med_RM"]))
    else:
        out.append("%-6d %2d %-14s %5d %5d %5d %4d %3s | %.4f  %.4f %s | (bez modelu M1)" % (F["D"], F["h"], F["zbior"], F["n_tot"], F["n_off"], F["n_par"], F["n_gt1"], str(F["n0"]) if F["n0"] is not None else "?", F["f"], F["se_f"], bb))
out.append("")
out.append("## T2. Odstępy zer NA prostej (P4/P9): r, κ = r − r_RM; σ_z2 (rejestracja), σ_AC (autokorelacja ρ₁, ρ₂), σ_boot; p dwustronne z σ_z2; p_Holm z rodziny informacyjnej „wszystkie formy z modelem” (rodziny z rejestracji w T4)")
out.append("# D      h  zbiór            n_r   r       σ_z2   σ_AC   σ_boot(%g/%g/%g)     | r_RM    κ        z_z2   z_AC   z_boot  p(σ_z2)   p_Holm   | P(s<½) dane  RM     z_boot z_min | ρ₁    ρ₂    | r_skel P(d<¼) (Z6b)" % (BLOK, BLOK / 2, BLOK / 4))
hall = {D: q for D, p, q in HOLM["P4/P9 κ (wszystkie formy z modelem — informacyjna)"]}
for F in FORMY.values():
    bb = "%.4f/%.4f/%.4f" % tuple(F["boot"][w]["r"] for w in (BLOK, BLOK / 2, BLOK / 4))
    if F["m1"]:
        z6 = Z6B.get(F["D"], {})
        out.append("%-6d %2d %-14s %5d  %.4f  %.4f %.4f %s | %.4f  %+.4f  %+6.2f %+6.2f %+6.2f  %-9s %-8s | %.4f %.4f %+6.2f %+6.2f | %+.3f %+.3f | %s %s" % (
            F["D"], F["h"], F["zbior"], F["n_r"], F["r"], F["se_r"], F["se_r_ac"], bb, F["r_RM"], F["kappa"], F["z_r"], F["z_r_ac"], F["z_r_boot"], p_str(F["p_r"], F["lp_r"]), p_str(hall.get(F["D"], float("nan"))),
            F["p_lt5"], F["p_lt5_RM"], F["z_lt5"], F["z_lt5_min"], F["rho1"], F["rho2"], ("%.3f" % z6["r_skel"]) if z6 else "  -  ", ("%.3f" % z6["p_lt25"]) if z6 else "  -  "))
    else:
        out.append("%-6d %2d %-14s %5d  %.4f  %.4f %.4f %s | (kontrola h = 1: model N = 13: 0.419 ± 0.01, B §3 P4) | P(s<½) %.4f | %+.3f %+.3f" % (F["D"], F["h"], F["zbior"], F["n_r"], F["r"], F["se_r"], F["se_r_ac"], bb, F["p_lt5"], F["rho1"], F["rho2"]))
out.append("")
out.append("## T3. κ łącznie — Stouffer Σz/√k (z σ_z2; w nawiasie z σ_AC), κ̄ nieważone ± √Σσ²/k (jak liczby rejestracji P9) i ważone 1/σ² — P9 (3), (4), (1), (2); trening post hoc")
for (typ, zb, h), a in sorted(AGR.items(), key=lambda kv: (str(kv[0][1]), kv[0][2])):
    out.append("#   %-20s h = %-2d k = %d (%s): Stouffer %+.2f (%+.2f), κ̄ nieważone %+.4f ± %.4f, ważone %+.4f ± %.4f" % (zb, h, a["k"], " ".join(str(D) for D in a["formy"]), a["stouffer"], a["stouffer_ac"], a["kappa_u"], a["sigma_u"], a["kappa_w"], a["sigma_w"]))
out.append("")
out.append("## T4. Korekta na wielokrotne porównania (Holm, α = %.4f = dwustronne 3σ; rodzina = pytanie × formy zbioru z rejestracji; „informacyjna” = poza rejestracją; P2: Bonferroni m = %d wg rejestracji)" % (ALFA, nP2))
for nazwa, lst in HOLM.items():
    out.append("#   %s: m = %d; istotne po Holmie: %s" % (nazwa, sum(1 for _, p, _ in lst if p == p), lista([D for D, p, q in lst if q == q and q < ALFA])))
    out.append("#      " + "  ".join("%d: p %s → %s" % (D, p_str(p), p_str(q)) for D, p, q in lst if p == p))
if BONF_P2: out.append("#   P2 Bonferroni (m = %d): %s" % (nP2, "  ".join("%d: %s (%s)" % (D, p_str(q), FORMY[D]["ks_kier"]) for D, q in BONF_P2.items())))
out.append("")
out.append("## T5. P2 (KS y wobec M1-RM) i P1a (M1-BJ: zera z Re ρ > σ₁ wobec oczekiwanej liczby; z)")
for F in FORMY.values():
    if F["m1"] and "ks_p" in F:
        p1 = F.get("p1a"); s = "  ".join("Re>%.1f: %d vs %.1f±%.1f (z %+.1f)" % (k, v["n"], v["exp"], v["se"], v["z"]) for k, v in p1.items()) if p1 else "P1a: bez M1-BJ (P9)"
        out.append("%-6d KS D = %.3f, p = %s (%s; mediana y %.3f vs %.3f) | %s" % (F["D"], F["ks_D"], p_str(F["ks_p"]), F["ks_kier"], F["y_q"][1], F["y_med_RM"], s))
out.append("")
out.append("## T6. P3 (out/p3_D<D>_T%d.txt): d zer poza prostą od najbliższego przecięcia składowych (jednostki π/L_t); test = zbiór potwierdzający, eksploracyjne opisowo" % T)
out.append("# D      zbiór          n_off  med    P(d>½) | losowe med P(d>½) | model med P(d>½) | KS p")
for D, v in sorted(P3.items(), key=lambda kv: -kv[0]):
    out.append("%-6d %-14s %5d  %.3f  %.4f | %.3f  %.4f | %s %s | %s" % (D, v["zbior"], v["n"], v["med"], v["p_gt5"], v["los_med"], v["los_gt5"],
                                                                    ("%.3f" % v["mod_med"]) if v["mod_med"] == v["mod_med"] else "  -  ", ("%.4f" % v["mod_gt5"]) if v["mod_gt5"] == v["mod_gt5"] else "  -   ",
                                                                    p_str(v["ks_p"]) if v["ks_p"] == v["ks_p"] else "-"))
out.append("")
out.append("## T7. M2 / M2′ (out/m2_porownanie_D<D>_T%d[_sur2].txt): κ_sur = r_sur − r_RM wobec κ; k = losowania (z certyfikatem); reguły (7), (7′) wymagają 5 z certyfikatem." % T)
out.append("#   UWAGA: r_sur z kod/m2_porownaj.py liczone wewnątrz bloków na surowych Δt, r (κ) tu — w całym paśmie w jednostkach π/L_t; różnica dla −20: 0.5222 wobec 0.5219 (≪ σ).")
for (D, tr), v in sorted(M2.items(), key=lambda kv: (kv[0][1], -kv[0][0])):
    out.append("%-6d %-3s k = %d (cert %d%s): r_sur = %.4f, f_sur = %.4f, P(Re>1) = %.3f; κ_sur = %s, κ = %s, σ(Q,sur) = %s; z(r) = %s, z(f_pas) = %s" % (
        D, tr, v["k"], v["k_cert"], "; NIEAKTUALNY" if v.get("nieaktualny") else "", v["r"], v["f"], v["p1"], ("%+.4f" % v["kappa_sur"]) if "kappa_sur" in v else "-", ("%+.4f" % v["kappa"]) if "kappa" in v else "-",
        ("%.4f" % v["r_sig"]) if "r_sig" in v else "-", ("%+.2f" % v["r_z"]) if "r_z" in v else "-", ("%+.2f" % v["fpas_z"]) if "fpas_z" in v else "-"))
if not M2: out.append("#   brak plików")
out.append("")
out.append("## T8. Z6b (out/z6b_heurystyka.json „szkielet”, uzupełniane z out/z6b_szkielet.txt): t₁ = π√|D|, pierwsze zero poza prostą, n_<, z_cos")
for D, v in sorted(Z6B.items(), key=lambda kv: -kv[0]):
    out.append("%-6d h = %2s: r_skel %.3f, r_dane %.4f, P(d<¼) %.3f, z_cos %+.2f, t₁ %.1f (okno ±%.1f), t_off,1 %.1f, n_< %d [%s]" % (D, v["h"], v["r_skel"], v["r_dane"], v["p_lt25"], v["z_cos"], v["t1"], v["okno"], v["t_off1"], v["n_lt"], v["zrodlo"]))
out.append("")
out.append("## STAN WERDYKTÓW (rejestracja B §3, klauzula po klauzuli; „CZEKA” = brak danych; werdykt końcowy: Z8_rekopis.md i artykul/, stan 22.12.2026)")
for w in W:
    out.append("#   %s" % w["test"])
    out.append("#      → %s%s" % (w["stan"], (" — " + w["opis"]) if w["opis"] else ""))
CZAS = time.time() - T0
out.append("")
out.append("# czas %.1f s" % CZAS)
txt = "\n".join(out) + "\n"
print(txt)
os.makedirs("out", exist_ok=True)
open("out/z7_tabele%s.txt" % SUFIKS, "w", encoding="utf-8", newline="\n").write(txt)


def czysc(o):
    if isinstance(o, dict): return {str(k): czysc(v) for k, v in o.items() if k not in ("cdf",)}
    if isinstance(o, (list, tuple)): return [czysc(v) for v in o]
    if isinstance(o, bool): return o
    if isinstance(o, (np.floating, float)): return None if o != o else float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.ndarray): return [czysc(v) for v in o.tolist()]
    return o

json.dump(czysc(dict(meta=dict(data=time.strftime("%Y-%m-%d %H:%M"), a=A, b=B_, blok=BLOK, NB=NB, seed=SEED, T=T, alfa=ALFA, konwencja=KONWENCJA, czas_s=CZAS,
                               python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                     formy=FORMY, agregaty={"%s|%s|%s" % k: v for k, v in AGR.items()}, holm=HOLM, bonferroni_P2=BONF_P2, P3=P3, Z6b=Z6B,
                     M2={"%d|%s" % k: v for k, v in M2.items()}, werdykty=W, kontrola=[dict(D=D, plik=fn, niezgodne=z) for D, fn, z in KONTROLA], ostrzezenia=OSTRZEZENIA)),
          open("out/z7_tabele%s.json" % SUFIKS, "w", encoding="utf-8", newline="\n"), ensure_ascii=False, indent=1)

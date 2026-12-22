# -*- coding: utf-8 -*-
"""
z8_tex_tabele.py — generator WIERSZY LICZBOWYCH tabel artykułu (artykul/tabele/*.tex) z out/z7_tabele.json
oraz plików PARI out/z3_pari_wer_D<D>_T1000.txt. Pliki zawierają tylko wiersze `a & b & c \\\\` (bez tekstu zależnego
od języka; zbiory form oznaczone symbolami \\mathcal{K,E,C,N}), włączane \\input wewnątrz tabular/longtable w artykule PL i EN.
Formaty liczb jak w kod/z8_tabele.py (te same miejsca dziesiętne i reguła zapisu p-wartości), bez przeliczeń statystyk;
jedyne wartości liczone tu: sumy zer po formach (tabele/sumy.tex) i (t_off,1 − t_1)/okno (jak w bloku C.7 generatora z8_tabele.py).

Użycie (z katalogu głównego projektu):  .venv\\Scripts\\python.exe kod/z8_tex_tabele.py [json=out/z7_tabele.json]
"""
import sys, os, re, json, math
sys.stdout.reconfigure(encoding="utf-8")

OPT = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
JSON = OPT.get("json", "out/z7_tabele.json")
OUTDIR = OPT.get("out", "artykul/tabele")
os.makedirs(OUTDIR, exist_ok=True)
d = json.load(open(JSON, encoding="utf-8"))
META, F, AGR, HOLM, BONF, P3, Z6B, M2 = (d["meta"], d["formy"], d["agregaty"], d["holm"], d["bonferroni_P2"], d["P3"], d["Z6b"], d["M2"])
T = META["T"]
assert not d.get("ostrzezenia"), d["ostrzezenia"]
for D, f in F.items():
    assert f.get("cert_min") == 1 and f.get("parzystosc_ok", True), D   # jak asercje z8_tabele.py: pełny certyfikat, parzystość par

# ---------- formatowanie (LaTeX, tryb matematyczny) ----------
def M(s): return "$%s$" % s
def fx(x, n=4, sign=False):
    if x is None or (isinstance(x, float) and math.isnan(x)): return "---"
    return M((("%+." + str(n) + "f") % x if sign else ("%." + str(n) + "f") % x))
def sci(m, e, cyfry=1): return M("%s\\cdot10^{%d}" % (("%." + str(cyfry) + "f") % m, e))
def p_tex(p):   # reguła p_md z kod/z8_tabele.py
    if p is None or p != p: return "---"
    if p >= 0.995: return M("1.0")
    if p >= 0.0995: return M("%.2f" % p)
    if p >= 0.00995: return M("%.2g" % p)
    if p == 0: return M("<10^{-304}")
    e = int(math.floor(math.log10(p))); m = p / 10 ** e
    if round(m, 1) >= 10: m /= 10; e += 1
    return sci(m, e)
def Dm(D): return M(str(D))
def pm(a, b, na=4, nb=4, sa=False): return M(("%+." + str(na) + "f" if sa else "%." + str(na) + "f") % a + "\\pm " + ("%." + str(nb) + "f") % b)
SYM = {"kontrola h = 1": "\\mathcal{K}", "eksploracyjny": "\\mathcal{E}", "potwierdzajacy": "\\mathcal{C}", "P9": "\\mathcal{N}"}
def zb(f): return M(SYM[f["zbior"]])
def kierunek(k): return M("\\leftarrow") if k == "w lewo" else (M("\\rightarrow") if k == "w prawo" else "---")
TF = lambda b: M("\\checkmark") if b else M("\\cdot")

def zapisz(nazwa, wiersze, uwaga=None):
    # wiersz = lista komórek; "\\midrule" jako element oznacza linię rozdzielającą grupy
    out = []
    for w in wiersze:
        if w == "\\midrule": out.append("\\midrule"); continue
        out.append(" & ".join(str(x) for x in w) + " \\\\")
    assert out[-1].endswith("\\\\")
    # ostatni wiersz bez \\: znacznik końca wiersza stawia plik główny (\input{...}\\); \\ na końcu pliku wczytywanego przez \input
    # psuje następną regułę booktabs (hook końca pliku LaTeX 2025-11 trafia do nowego wiersza: „Misplaced \noalign”)
    out[-1] = out[-1][:-2].rstrip()
    open(os.path.join(OUTDIR, nazwa + ".tex"), "w", encoding="utf-8", newline="\n").write("\n".join(out) + "\n")

KOL = ["-4", "-8"]
def zestaw(grupy):
    """lista D (str) wg grup, każda grupa posortowana po |D|; między grupami \\midrule"""
    res = []
    for g in grupy:
        ds = sorted([D for D, f in F.items() if f["zbior"] == g], key=lambda x: abs(int(x)))
        if ds:
            if res: res.append("\\midrule")
            res += ds
    return res
GR_ALL = ["kontrola h = 1", "eksploracyjny", "potwierdzajacy", "P9"]
GR_MOD = ["eksploracyjny", "potwierdzajacy", "P9"]

# ---------- PARI ----------
def pari(D):
    fn = "out/z3_pari_wer_D%s_T%d.txt" % (D, T)
    if not os.path.exists(fn): return None
    s = open(fn, encoding="utf-8", errors="replace").read()
    m_tot = re.search(r"N_tot \(winding\) = [0-9.]+ / [0-9.]+ -> (\d+)", s)
    m_lz = re.search(r"N_on \(lfunzeros\) = (\d+)", s)
    m_li = re.search(r"lista Arb: na prostej (\d+) \(potwierdzone zmiana znaku lfunhardy: (\d+), NIE: (\d+)\); poza prosta \(Re>1/2\) (\d+) \(potwierdzone Newtonem: (\d+), NIE: (\d+)\)", s)
    m_mx = re.search(r"max \|rho_PARI - rho_Arb\| = ([0-9.]+) ?E(-?\d+)", s)
    assert m_tot and m_li and m_lz, fn
    return dict(n_tot=int(m_tot.group(1)), lfz=int(m_lz.group(1)), on=int(m_li.group(1)), on_ok=int(m_li.group(2)), on_nie=int(m_li.group(3)),
                par=int(m_li.group(4)), par_ok=int(m_li.group(5)), par_nie=int(m_li.group(6)),
                maxd=float(m_mx.group(1)) * 10.0 ** int(m_mx.group(2)) if m_mx else None)

# ---------- 1. zliczenia całego prostokąta (+ sumy) ----------
w = []; S = dict(tot=0, on=0, off=0, par=0, n0=0); maxd = None; nform_pari = 0
for D in zestaw(GR_ALL):
    if D == "\\midrule": w.append(D); continue
    f = F[D]; p = pari(D); n_off = f["n_off_csv"]
    assert f["n_tot_csv"] == f["n_on_csv"] + n_off and n_off % 2 == 0
    S["tot"] += f["n_tot_csv"]; S["on"] += f["n_on_csv"]; S["off"] += n_off; S["par"] += n_off // 2; S["n0"] += f["n0"]
    if p is None:
        assert f["h"] == 1; pc = ["---", "---", "---"]
    else:
        assert p["n_tot"] == f["n_tot_csv"] and p["on"] == f["n_on_csv"] and p["par"] == n_off // 2 and not p["on_nie"] and not p["par_nie"], D
        pc = [M("%d/%d" % (p["on_ok"], p["on"])), M("%d/%d" % (p["par_ok"], p["par"])), M("%d" % p["lfz"])]
        nform_pari += 1
        if p["maxd"] is not None and (maxd is None or p["maxd"] > maxd[0]): maxd = (p["maxd"], D)
    w.append([Dm(D), M(f["h"]), zb(f), f["n_tot_csv"], f["n_on_csv"], n_off, n_off // 2, f["n0"]] + pc)
zapisz("zliczenia", w)
assert len(F) == 23
nbliskie = [D for D in F if (p := pari(D)) and p["lfz"] < p["on"]]
with open(os.path.join(OUTDIR, "sumy.tex"), "w", encoding="utf-8", newline="\n") as o:
    def tys(n): return "{:,}".format(n).replace(",", "\\,")
    o.write("%% generowane przez kod/z8_tex_tabele.py z %s (%s); sumy po 23 formach z wiersza „# WYNIK” dziennika (pełny prostokąt, konwencja §2)\n" % (JSON, META["data"]))
    for k, v in [("sumNtot", S["tot"]), ("sumNon", S["on"]), ("sumNoff", S["off"]), ("sumPary", S["par"]), ("sumNzero", S["n0"]),
                 ("liczbaFormPARI", nform_pari), ("liczbaFormBlisko", len(nbliskie))]:
        o.write("\\newcommand{\\%s}{%s}\n" % (k, tys(v)))
    o.write("\\newcommand{\\maxRoznicaPARI}{%s}\n" % ("%.2f\\cdot10^{%d}" % (maxd[0] / 10 ** math.floor(math.log10(maxd[0])), math.floor(math.log10(maxd[0])))))
    o.write("\\newcommand{\\maxRoznicaPARIforma}{%s}\n" % maxd[1])
    o.write("\\newcommand{\\formyBlisko}{%s}\n" % ", ".join("$%s$" % D for D in nbliskie))
print("sumy:", S, "formy PARI:", nform_pari, "lfunzeros<N_on:", nbliskie, "max|dRho|:", maxd)

# ---------- 2. P1b: odsetek poza prostą ----------
w = []
for D in zestaw(GR_MOD):
    if D == "\\midrule": w.append(D); continue
    f = F[D]; tz = lambda t: fx(t["z"], 2, True) if t else "---"
    w.append([Dm(D), M(f["h"]), zb(f), fx(f["f"]), fx(f["se_f"]), fx(f["boot"]["100.0"]["f"]), fx(f["f_RM"]), fx(f["delta_f"], 4, True), fx(f["z_f"], 2, True),
              tz(f.get("trend")), tz(f.get("trend_f"))])
zapisz("odsetek", w)

# ---------- 3. P1a: pasy Re > sigma1 ----------
def p1a_row(D, kols):
    f = F[D]; r = [Dm(D), zb(f)]
    for s1 in kols:
        q = f["p1a"][s1]
        r.append(M("%d\\,/\\,%.1f\\pm%.1f\\;(%s)" % (q["n"], q["exp"], q["se"], ("%+.1f" % q["z"]))))
    return r
for nazwa, kols in (("p1a_3", ("0.6", "0.7", "0.8")), ("p1a_2", ("0.9", "1.0"))):
    w = []
    for D in zestaw(["eksploracyjny", "potwierdzajacy"]):
        w.append(D if D == "\\midrule" else p1a_row(D, kols))
    zapisz(nazwa, w)

# ---------- 4. P2: rozkład y ----------
def y_row(D):
    f = F[D]; q = f.get("y_q") or []; bon = BONF.get(D)
    return [Dm(D), M(f["h"]), zb(f), f["n_y"], M("/".join("%.2f" % x for x in q)) if q and q[0] is not None else "---", fx(f.get("y_med_RM"), 2), fx(f.get("ks_D"), 3),
            p_tex(f.get("ks_p")), kierunek(f.get("ks_kier")), p_tex(bon) if bon is not None else "---"]
w = [y_row(D) for D in sorted([D for D, f in F.items() if f["zbior"] == "potwierdzajacy" and f["h"] == 2], key=lambda x: abs(int(x)))]
w += ["\\midrule"] + [y_row(D) for D in sorted([D for D, f in F.items() if f["zbior"] == "potwierdzajacy" and f["h"] != 2], key=lambda x: abs(int(x)))]
w += ["\\midrule"] + [y_row(D) for D in sorted([D for D, f in F.items() if f["zbior"] == "eksploracyjny"], key=lambda x: abs(int(x)))]
w += ["\\midrule"] + [y_row(D) for D in sorted([D for D, f in F.items() if f["zbior"] == "P9"], key=lambda x: abs(int(x)))]
zapisz("rozklad_y", w)

# ---------- 5. P3 ----------
w = []
for g in ("potwierdzajacy", "eksploracyjny"):
    if w: w.append("\\midrule")
    for D in sorted([D for D in P3 if P3[D]["zbior"] == g], key=lambda x: abs(int(x))):
        q = P3[D]
        w.append([Dm(D), M(SYM[g]), q["n"], fx(q["med"], 3), M("0") if q["p_gt5"] == 0 else fx(q["p_gt5"], 4),
                  M("%.3f\\,/\\,%.4f" % (q["los_med"], q["los_gt5"])),
                  M("%.3f\\,/\\,%.4f" % (q["mod_med"], q["mod_gt5"])) if q["mod_med"] is not None else "---",
                  p_tex(q["ks_p"]) if q["ks_p"] is not None else "---"])
zapisz("p3", w)

# ---------- 6. P4/P9: odstępy r ----------
w = []
for D in zestaw(GR_ALL):
    if D == "\\midrule": w.append(D); continue
    f = F[D]
    base = [Dm(D), M(f["h"]), zb(f), f["n_r"], fx(f["r"]), fx(f["se_r"]), fx(f["se_r_ac"])]
    if "r_RM" in f:
        w.append(base + [fx(f["r_RM"]), fx(f["kappa"], 4, True), fx(f["z_r"], 2, True), fx(f["z_r_ac"], 2, True), fx(f["p_lt5"]), fx(f["p_lt5_RM"]), fx(f["rho1"], 2, True)])
    else:
        assert f["h"] == 1
        w.append(base + [M("(0.419\\pm0.01)"), "---", "---", "---", fx(f["p_lt5"]), "---", fx(f["rho1"], 2, True)])
zapisz("odstepy", w)

# ---------- 7. agregaty (T3) ----------
w = []
for g in ("eksploracyjny", "potwierdzajacy", "P9", "trening (post hoc)"):
    if w: w.append("\\midrule")
    sym = SYM.get(g, "\\mathcal{E}\\cup\\mathcal{C}")
    for klucz, a in AGR.items():
        _, zbk, h = klucz.split("|")
        if zbk != g: continue
        w.append([M(sym), M(h), M(a["k"]), M(",\\,".join(str(x) for x in a["formy"])), fx(a["stouffer"], 2, True), fx(a["stouffer_ac"], 2, True),
                  pm(a["kappa_u"], a["sigma_u"], 4, 4, True), pm(a["kappa_w"], a["sigma_w"], 4, 4, True)])
zapisz("agregaty", w)

# ---------- 8. M2 / M2' ----------
def tryb(t): return M("\\mathrm{M2}" + ("'" if "'" in t or "′" in t else ""))
def m2_row(m):
    pz = m.get("p1_z")
    return [Dm(m["D"]), tryb(m["tryb"]), M(m["k_cert"]), fx(m["r_sur"]), fx(m["f_sur"]), fx(m["fpas_sur"]), fx(m.get("p1_sur", m["p1"]), 3),
            fx(m["kappa_sur"], 4, True), fx(m["kappa"], 4, True), fx(m["r_sig"]), fx(m["r_z"], 2, True), fx(m["fpas_z"], 2, True), fx(pz, 2, True) if pz is not None else "---"]
DEC = [("-148", "M2"), ("-148", "M2'"), ("-228", "M2"), ("-228", "M2'"), ("-840", "M2'")]
def klucz2(D, t): return "%s|%s" % (D, t)
assert all(klucz2(*x) in M2 for x in DEC)
w = [m2_row(M2[klucz2(*x)]) for x in DEC]
zapisz("m2_decyzyjny", w)
OPIS = sorted([k for k in M2 if (M2[k]["D"], M2[k]["tryb"]) not in [(int(D), t) for D, t in DEC]], key=lambda k: abs(M2[k]["D"]))
zapisz("m2_opisowe", [m2_row(M2[k]) for k in OPIS])
assert len(OPIS) + len(DEC) == len(M2)
# pełne różnice Z_Q − surogat (dodatek)
w = []
for k in [klucz2(*x) for x in DEC] + OPIS:
    m = M2[k]
    w.append([Dm(m["D"]), tryb(m["tryb"]), m["n_tot"], fx(m["r_Q"]), fx(m["r_sur"]), M("%+.4f\\pm%.4f\\;(%+.2f)" % (m["r_diff"], m["r_sig"], m["r_z"])),
              fx(m["fpas_Q"]), fx(m["fpas_sur"]), M("%+.4f\\pm%.4f\\;(%+.2f)" % (m["fpas_diff"], m["fpas_sig"], m["fpas_z"]))])
    if k == klucz2(*DEC[-1]): w.append("\\midrule")
zapisz("m2_roznice", w)

# ---------- 9. Z6b ----------
def z6b_row(D, ext=False):
    q = Z6B[D]; tx = str(q.get("zrodlo", "")).startswith("txt")
    r = [Dm(D), M(q["h"]), fx(q["r_skel"], 3), fx(q["r_dane"], 4), fx(q["p_lt25"], 2 if tx else 3), fx(q["z_cos"], 2, True), fx(q["t1"], 1), fx(q["t_off1"], 1), M(q["n_lt"])]
    if ext: r += [fx(q["okno"], 1), fx((q["t_off1"] - q["t1"]) / q["okno"], 2, True)]
    return r
tren = sorted([D for D in Z6B if F[D]["zbior"] in ("eksploracyjny", "potwierdzajacy")], key=lambda x: abs(int(x)))
p9t = sorted([D for D in Z6B if F[D]["zbior"] == "P9" and D != "-35"], key=lambda x: abs(int(x)))
assert len(tren) + len(p9t) + 1 == len(Z6B) == 21 and "-35" in Z6B
for ext, suf in ((False, ""), (True, "_okno")):
    w = [z6b_row(D, ext) for D in tren] + ["\\midrule"] + [z6b_row("-35", ext)] + ["\\midrule"] + [z6b_row(D, ext) for D in p9t]
    zapisz("z6b" + suf, w)

# ---------- 10. dodatek: pasmo, odstępy rozszerzone, bloki, Holm ----------
w = []
for D in zestaw(GR_ALL):
    if D == "\\midrule": w.append(D); continue
    f = F[D]; b = f["boot"]
    w.append([Dm(D), M(f["h"]), f["n_tot"], f["n_off"], f["n_par"], f["n_gt1"], f["n0"], fx(f["f"]), fx(f["se_f"]),
              M("%.4f/%.4f/%.4f" % (b["100.0"]["f"], b["50.0"]["f"], b["25.0"]["f"])), fx(f["z_f_boot"], 2, True) if "z_f_boot" in f else "---"])
zapisz("pasmo", w)

KAPPA_INF = "P4/P9 κ (wszystkie formy z modelem — informacyjna)"
phol = {str(D): (p, ph) for D, p, ph in HOLM[KAPPA_INF]}
w = []
for D in zestaw(GR_ALL):
    if D == "\\midrule": w.append(D); continue
    f = F[D]; b = f["boot"]
    base = [Dm(D), M(f["h"]), M("%.4f/%.4f/%.4f" % (b["100.0"]["r"], b["50.0"]["r"], b["25.0"]["r"]))]
    if "r_RM" in f:
        w.append(base + [fx(f["z_r_boot"], 2, True), p_tex(f["p_r"]), p_tex(phol[D][1]) if D in phol else "---", fx(f["d_p5"], 4, True),
                         M("%.4f/%.4f/%.4f\\,/\\,%.4f" % (b["100.0"]["p_lt5"], b["50.0"]["p_lt5"], b["25.0"]["p_lt5"], f["se_p5_binom"])),
                         M("%+.2f\\,/\\,%+.2f" % (f["z_lt5"], f["z_lt5_min"])), fx(f["rho1"], 3, True), fx(f["rho2"], 3, True), fx(f["E_s"], 3)])
    else:
        w.append(base + ["---", "---", "---", "---", M("%.4f/%.4f/%.4f\\,/\\,%.4f" % (b["100.0"]["p_lt5"], b["50.0"]["p_lt5"], b["25.0"]["p_lt5"], f["se_p5_binom"])),
                         "---", fx(f["rho1"], 3, True), fx(f["rho2"], 3, True), fx(f["E_s"], 3)])
zapisz("odstepy_ext", w)

def bloki(pole, nazwa):
    w = []
    for D in zestaw(GR_MOD):
        if D == "\\midrule": w.append(D); continue
        t = F[D].get(pole)
        if not t: raise SystemExit("brak %s dla %s" % (pole, D))
        assert t["nbl"] == 9 and len(t["bloki"]) == 9
        w.append([Dm(D)] + [fx(x, 4, True) if pole == "trend" else fx(x, 4) for x in t["bloki"]] +
                 [M("%+.2f\\pm%.2f" % (t["slope"] * 1e4, t["se"] * 1e4)), fx(t["z"], 2, True)])
    zapisz(nazwa, w)
bloki("trend", "bloki_delta"); bloki("trend_f", "bloki_f")

def holm_rows(k):
    return [[Dm(D), p_tex(p), p_tex(ph), TF(ph is not None and ph == ph and ph < META["alfa"])] for D, p, ph in HOLM[k]]
NAZWY = {"P1b Δf (trening, opisowe — informacyjna)": "holm_P1b", "P2 KS (potwierdzajacy h = 2; rejestracja: Bonferroni formy × pasma)": "holm_P2KS_potw",
         "P2 KS (trening, 9 form — informacyjna)": "holm_P2KS_trening", "P4 κ (potwierdzajacy h = 2)": "holm_P4_potw",
         KAPPA_INF: "holm_P4P9_inf", "P9 κ (nowa próbka)": "holm_P9"}
assert set(NAZWY) == set(HOLM), set(HOLM) ^ set(NAZWY)
for k, nz in NAZWY.items(): zapisz(nz, holm_rows(k))
zapisz("bonferroni_P2", [[Dm(D), p_tex(F[D]["ks_p"]), p_tex(b), TF(b < 1e-3)] for D, b in BONF.items()])
print("OK:", sorted(os.listdir(OUTDIR)))

# ---------- 11. pasmo (10^3, 10^4]: dwie formy eksploracyjne (drugi JSON: z7_analiza.py T=10000 a=1000 b=10000) ----------
JSON2 = OPT.get("json2", "out/z7_tabele_a1000_b10000.json")
if os.path.exists(JSON2):
    d2 = json.load(open(JSON2, encoding="utf-8"))
    F2, META2 = d2["formy"], d2["meta"]
    assert (META2["a"], META2["b"], META2["T"]) == (1000.0, 10000.0, 10000) and (META["a"], META["b"]) == (100.0, 1000.0), "pasma JSON-ów"
    DS2 = sorted(F2, key=lambda x: abs(int(x)))
    assert DS2 == ["-20", "-24"], DS2
    # ostrzeżenia/kontrole tego pliku znane i nieistotne dla liczb tabeli: (i) Z6b porównuje r pasma (10^2,10^3] z r pasma (10^3,10^4] (inne pasmo),
    # (ii) brak plików z2_test dla T = 10^4 (kontrola 2); kontrola 1 (CSV wobec dziennika, parzystość) w pliku wyżej jest wykonywana przy odczycie
    assert all(w.startswith("Z6b:") for w in d2["ostrzezenia"]), d2["ostrzezenia"]
    assert all(k["niezgodne"] == ["BRAK pliku z2_test"] for k in d2["kontrola"]), d2["kontrola"]
    for D in DS2:
        f = F2[D]
        assert f["cert_min"] == 1 and f["parzystosc_ok"] and f["n_tot_csv"] == f["wynik_dziennik"][0] and f["n_off_csv"] == f["wynik_dziennik"][2], D
        # spójność pasm: całość [0.05,10^4] = całość [0.05,10^3] + pasmo (10^3,10^4]
        assert F[D]["n_tot_csv"] + f["n_tot"] == f["n_tot_csv"] and F[D]["n_off_csv"] + f["n_off"] == f["n_off_csv"], D
    # zera z Re s > 1 wprost z listy zer (CSV certyfikatu): położenie i zgodność liczby z JSON-em
    def zera_gt1(D):
        fn = "out/zq_cert_D%s_T10000_zeros.csv" % D
        res = []
        for l in open(fn, encoding="utf-8"):
            p = l.strip().split(",")
            if p[0] == "off" and float(p[1]) > 1.0: res.append((float(p[1]), float(p[2]), float(p[3])))
        assert len(res) == F2[D]["n_gt1"], (D, len(res), F2[D]["n_gt1"])
        return sorted(res, key=lambda x: x[1])
    G1 = {D: zera_gt1(D) for D in DS2}
    # N_tot(10^3,10^4] = N_tot(całość 10^4) − N_tot(całość 10^3) − zera z paska? (kontrola spójności: pasmo (10^2,10^3] i [0.05,10^2] nie są potrzebne)
    cell = lambda g: [g(D) for D in DS2]
    w = []
    w.append(["$N_{\\rm tot}$"] + cell(lambda D: F2[D]["n_tot"]))
    w.append(["$N_{\\rm off}$"] + cell(lambda D: F2[D]["n_off"]))
    w.append(["$N_{\\Re s>1}$"] + cell(lambda D: F2[D]["n_gt1"]))
    for k in range(max(len(v) for v in G1.values())):
        w.append(["$\\rho_{%d}\\ (\\Re\\rho>1)$" % (k + 1)] + cell(lambda D: M("%.5f+%.4f\\,i" % (G1[D][k][0], G1[D][k][1])) if k < len(G1[D]) else "---"))
    w.append(["$N_{\\rm tot}/N_{\\rm on}/N_{\\rm off}$, $[0.05,10^4]$"] + cell(lambda D: M("%d/%d/%d" % tuple(F2[D]["wynik_dziennik"]))))
    w.append("\\midrule")
    w.append(["$f$"] + cell(lambda D: fx(F2[D]["f"])))
    w.append(["$\\sigma_{z2}(f)$"] + cell(lambda D: fx(F2[D]["se_f"])))
    w.append(["$f_{\\mathrm{RM}}$"] + cell(lambda D: fx(F2[D]["f_RM"])))
    w.append(["$\\Delta=f-f_{\\mathrm{RM}}$"] + cell(lambda D: fx(F2[D]["delta_f"], 4, True)))
    w.append(["$z=\\Delta/\\sigma_{z2}$"] + cell(lambda D: fx(F2[D]["z_f"], 2, True)))
    w.append("\\midrule")
    w.append(["$r$"] + cell(lambda D: fx(F2[D]["r"])))
    w.append(["$r_{\\mathrm{RM}}$"] + cell(lambda D: fx(F2[D]["r_RM"])))
    w.append(["$\\kappa=r-r_{\\mathrm{RM}}\\ (\\pm\\sigma_{z2})$"] + cell(lambda D: pm(F2[D]["kappa"], F2[D]["se_r"], 4, 4, True)))
    w.append(["$z=\\kappa/\\sigma_{z2}$"] + cell(lambda D: fx(F2[D]["z_r"], 2, True)))
    w.append(["$z_{\\rm AC}=\\kappa/\\sigma_{\\rm AC}$"] + cell(lambda D: fx(F2[D]["z_r_ac"], 2, True)))
    w.append("\\midrule")
    w.append(["$\\mathrm{med}(y)\\,/\\,\\mathrm{med}_{\\rm RM}$"] + cell(lambda D: M("%.2f\\,/\\,%.2f" % (F2[D]["y_q"][1], F2[D]["y_med_RM"]))))
    w.append(["KS: $D_{\\rm KS}$, $p$, $\\leftarrow/\\rightarrow$"] + cell(lambda D: M("%.3f,\\ %s,\\ %s" % (F2[D]["ks_D"], p_tex(F2[D]["ks_p"]).strip("$"), kierunek(F2[D]["ks_kier"]).strip("$")))))
    zapisz("wys", w)

    # P9 (6): trwałość, rachunek z opublikowanych liczb obu plików (nie wynik narzędzia analitycznego)
    w = []
    for D in ("-20", "-24", "-84"):
        if D not in F2:
            assert D in F and D not in F2
            w.append([Dm(D), "---", "---", "---", "---", "---", "---"]); continue
        k1, s1, k2, s2 = F[D]["kappa"], F[D]["se_r"], F2[D]["kappa"], F2[D]["se_r"]
        sg = math.hypot(s1, s2); dk = k2 - k1; zz = dk / sg
        w.append([Dm(D), pm(k1, s1, 4, 4, True), pm(k2, s2, 4, 4, True), fx(dk, 4, True), fx(sg, 4), fx(zz, 2, True), TF(k2 >= k1 - 3 * sg)])
    zapisz("wys_p9_6", w)
    print("wys: OK; zera Re>1:", G1)

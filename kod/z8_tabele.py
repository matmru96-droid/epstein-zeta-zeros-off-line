# -*- coding: utf-8 -*-
"""
z8_tabele.py — generator tabel Markdown §5 rękopisu Z8_rekopis.md z JEDNEGO źródła: out/z7_tabele.json
(wynik kod/z7_analiza.py) oraz plików weryfikacji PARI out/z3_pari_wer_D<D>_T1000.txt (kolumna PARI tabeli 5.1).
K10 część 2 (28.10.2026; ULTRAPLAN §11.5 „tabele przepisane ręcznie — generator z out/z7_tabele.json”); v2 po recenzji 28.10
(out/test_k10_rec_B.txt): bez podwójnego escapowania „|”, zakres per blok, kolumna zbiór w 5.2/5.3, puste wiersze wokół tabel,
asercje cert_min/parzystość/kontrola, porównanie dosłowne, proweniencja w out/z8_tabele.md.

Użycie (z katalogu głównego projektu):
  python kod/z8_tabele.py                 — zapisuje wszystkie bloki do out/z8_tabele.md (nic nie zmienia w rękopisie)
  python kod/z8_tabele.py porownaj        — (także zapisuje out/z8_tabele.md) porównuje bloki rękopisu (między znacznikami)
                                            z wygenerowanymi: najpierw dosłownie (IDENTYCZNY), a przy różnicy liczby wiersz po
                                            wierszu (klucz = numer tabeli w bloku + pierwsza komórka bez nawiasów, dla wierszy tekstowych
                                            cała pierwsza i trzecia komórka; zbiory tokenów liczbowych — kolejność kolumn
                                            i powtórzenia nie są sprawdzane, to tylko sygnał, gdzie patrzeć)
  python kod/z8_tabele.py wstaw           — podmienia bloki w Z8_rekopis.md między znacznikami <!-- Z8TAB id --> … <!-- /Z8TAB id -->
                                            (blok bez znacznika w rękopisie jest pomijany z ostrzeżeniem); zapis UTF-8, LF
  opcje: json=<plik> (domyślnie out/z7_tabele.json), rekopis=<plik> (domyślnie Z8_rekopis.md), sufiks=<s> (id bloków id+s,
         np. sufiks=_T4 dla pasma (10³, 10⁴] — K2)

Bloki (id = numer podsekcji §5): 5.1 zliczenia całego prostokąta (pola *_csv = wiersz „# WYNIK” dziennika, kontrola 1 narzędzia Z7;
PARI z plików), 5.2 P1a, 5.3 P1b/P7, 5.4 P2, 5.5 P3, 5.6 P4/P9 (+ linie agregatów T3 i Holma T4), 5.7 M2/M2′, 5.8 Z6b,
5.10 werdykty (pełna lista z JSON, kolumna „co rozstrzyga” ze słownika ROZSTRZYGA poniżej — ręczny, sprawdzać przy zmianach planu).
Dodatek C (K10 cz. 3, 28.10.2026; decyzja K10-7): bloki C.1–C.8 — tabele pełne: C.1 pasmo (T1: zliczenia, f, σ_z2/σ_boot, Δ, z, p, trendy, y),
C.2 odstępy (T2: r, σ_z2/σ_AC/σ_boot, κ, z, p, p_Holm, P(s<½) z σ, ρ₁, ρ₂, E s), C.3 wartości blokowe Δ i f (trend), C.4 rodziny Holma i Bonferroni P2
(T4), C.5 agregaty (T3), C.6 M2/M2′ (T7: r, f_pas, f, P(Re s > 1) z różnicami Z_Q − Z_sur; mediana y tylko w pliku porównania), C.7 Z6b z oknem (T8),
C.8 parametry przebiegu („meta”) i kontrola 2. v6 po weryfikacji wdrożenia (out/test_k10_rec_C_weryfikacja.txt).
Teksty „Stan: …” pod tabelami pozostają ręczne (poza znacznikami) i wymagają aktualizacji po każdej podmianie.
Konwencje liczb: minus typograficzny „−”, p w notacji a·10⁻ᵇ poniżej 10⁻², liczby pasma (a, b] z JSON (n_tot, f, r …) poza blokiem 5.1.
Etykiety rygoru: jak nagłówek §5 rękopisu (5.1–5.4, 5.6 i C.1–C.5: NUMERYCZNE z certyfikatem Arb (13 form) i potwierdzeniem PARI (11 form h ≥ 2;
−4, −8 tylko Arb) + model MC; 5.5: składowe bez certyfikatu + model MC; 5.7 i C.6: Z_Q jak 5.1, surogaty z certyfikatem Arb w prostokącie [−2, 3] × [0.05, T]
bez dowodu braku zer poza nim, bez PARI i bez drugiej implementacji; 5.8 i C.7: HEURYSTYKA/SZKIC; 5.10: zestawienie stanu pośredniego; C.8: metadane
przebiegu); bez sprawdzenia przez człowieka. v5 po recenzji K10 cz. 3 (out/test_k10_rec_C.txt): p_md na granicach, asercja znaku nowej linii,
Holm odporny na null, gałąź h = 1 jawna, Z6b z cyframi źródła txt i ostrzeżeniem o brakującym wpisie, C.3 bez wartości blokowych przy > 12 blokach,
kontrola 2 „NIE WYKONANA”, N_0 w C.6 (pole n0 — po uzupełnieniu kod/z7_analiza.py), klucze `porownaj` z numerem tabeli.
"""
import sys, os, re, json, math, time, hashlib
sys.stdout.reconfigure(encoding="utf-8")

ARGS = [a for a in sys.argv[1:] if "=" not in a]
OPT = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
JSON = OPT.get("json", "out/z7_tabele.json")
REKOPIS = OPT.get("rekopis", "Z8_rekopis.md")
SUF = OPT.get("sufiks", "")
OUT = "out/z8_tabele%s.md" % SUF

d = json.load(open(JSON, encoding="utf-8"))
META, F, AGR, HOLM, BONF, P3, Z6B, M2, WER = (d["meta"], d["formy"], d["agregaty"], d["holm"], d["bonferroni_P2"],
                                              d["P3"], d["Z6b"], d["M2"], d["werdykty"])
ALFA = META["alfa"]
A, B_ = META["a"], META["b"]
T = META["T"]
OSTRZ = []
WEJSCIA = [JSON]

# ---------- asercje wejścia (kontrola 1/2 narzędzia Z7, certyfikaty, parzystość) ----------
for k in d.get("kontrola", []):
    nz = [str(x) for x in (k.get("niezgodne") or [])]
    if nz and all(x.startswith(("POMINIĘTA", "BRAK")) for x in nz): OSTRZ.append("kontrola 2 narzędzia Z7 NIE WYKONANA dla %s: %s" % (k.get("D"), "; ".join(nz)))
    elif nz: OSTRZ.append("kontrola 2 narzędzia Z7 niezgodna dla %s: %s" % (k.get("D"), "; ".join(nz)))
for D, f in F.items():
    if f.get("cert_min") != 1: OSTRZ.append("%s: cert_min = %s (lista bez pełnego certyfikatu)" % (D, f.get("cert_min")))
    if not f.get("parzystosc_ok", True): OSTRZ.append("%s: parzystość par nie zgadza się (parzystosc_ok = False)" % D)
    if f["n_off_csv"] % 2: OSTRZ.append("%s: N_off nieparzyste" % D)
for o in d.get("ostrzezenia", []): OSTRZ.append("z7_analiza: %s" % o)

# ---------- formatowanie ----------
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
def mi(s): return str(s).replace("-", "−")
def Dmd(D): return mi(D)
def pot10(x):
    """10² dla 100, 10³ dla 1000, inaczej liczba"""
    if x > 0 and abs(math.log10(x) - round(math.log10(x))) < 1e-9: return "10" + str(int(round(math.log10(x)))).translate(SUP)
    return "%g" % x
PASMO = "(%s, %s]" % (pot10(A), pot10(B_))
def fx(x, n=4, sign=False):
    if x is None or (isinstance(x, float) and math.isnan(x)): return "—"
    s = ("%+." + str(n) + "f") % x if sign else ("%." + str(n) + "f") % x
    return mi(s)
def sci(m, e, cyfry=1): return "%s·10%s" % (("%." + str(cyfry) + "f") % m, str(e).translate(SUP))
def sci_n(x, cyfry=2):
    """x w notacji a·10ᵇ z `cyfry` miejscami mantysy (zaokrąglenie zwykłe)"""
    e = int(math.floor(math.log10(x))); m = round(x / 10 ** e, cyfry)
    if m >= 10: m /= 10; e += 1
    return sci(m, e, cyfry)
def p_md(p):
    if p is None or p != p: return "—"
    if p >= 0.995: return "1.0"
    if p >= 0.0995: return mi("%.2f" % p)       # granice notacji (recenzja K10 cz. 3 poz. 24): 0.0995 → „0.10”, 0.00995 → „0.01”
    if p >= 0.00995: return mi("%.2g" % p)
    if p == 0: return "< 10⁻³⁰⁴"                 # p_z narzędzia Z7 zwraca 0 dla log p < −700
    e = int(math.floor(math.log10(p))); m = p / 10 ** e
    if round(m, 1) >= 10: m /= 10; e += 1
    return sci(m, e)
def sci_up(x, cyfry=2):
    """x zaokrąglone W GÓRĘ do `cyfry` miejsc mantysy (do nierówności „≤”)"""
    e = int(math.floor(math.log10(x))); m = math.ceil(x / 10 ** e * 10 ** cyfry - 1e-9) / 10 ** cyfry
    if m >= 10: m /= 10; e += 1
    return "%s·10%s" % (("%." + str(cyfry) + "f") % m, str(e).translate(SUP))
def esc(s): return str(s).replace("|", "\\|")
def ladnie(s):
    """tekst narzędzia Z7 (ASCII) w notacji rękopisu: 2.1e-01 → 2.1·10⁻¹, minus przed liczbą → −, {'w lewo': [-148]} → w lewo: −148"""
    s = str(s)
    s = re.sub(r"\{'([^']+)': \[([^\]]*)\]\}", r"\1: \2", s)
    def _sci(m):
        e = (("-" if m.group(2) == "-" else "") + str(int(m.group(3)))).translate(SUP)
        return "10%s" % e if m.group(1) == "1" else "%s·10%s" % (m.group(1), e)
    s = re.sub(r"(?<![\w.])(\d(?:\.\d+)?)e([+-])(\d+)", _sci, s)
    s = re.sub(r"(?<![\w.])-(?=\d)", "−", s)
    return s
ZB = {"kontrola h = 1": "kontrola", "eksploracyjny": "ekspl.", "potwierdzajacy": "potw.", "P9": "P9"}
def rodzina(k): return k.replace("potwierdzajacy", "potwierdzający")
def m_rodz(k): return sum(1 for _, p, _ in HOLM[k] if p is not None and p == p)     # m bez null/NaN (jak T4 narzędzia Z7)
def tz(t): return fx(t["z"], 2, True) if t else "—"          # trend/trend_f = None przy < 4 blokach z N_tot ≥ 20 (weryfikacja K10 cz. 3)
def ostrz(msg):
    if msg not in OSTRZ: OSTRZ.append(msg)
def zbior_z6b(D, zb):
    """etykieta zbioru w tabelach Z6b (5.8, C.7); forma spoza zbiorów JSON → „?” i ostrzeżenie"""
    if zb == "P9": return "P9, wyłączone z rejestracji Z6b (odebrane 24.10 rano)" if D == "-35" else "P9 — TEST"
    if zb in ("eksploracyjny", "potwierdzajacy"): return "trening (post hoc)"
    ostrz("Z6b: %s spoza zbiorów JSON (zbior = %s)" % (Dmd(D), zb)); return "?"
def z6b_txt(q): return str(q.get("zrodlo", "")).startswith("txt")     # wpis z out/z6b_szkielet.txt: P(d<¼) 2 cyfry (r (dane) ma tam 4)

def forma_glowna(D):
    D = int(D)
    if D % 4 == 0: return "(1, 0, %d)" % (-D // 4)
    return "(1, 1, %d)" % ((1 - D) // 4)

# ---------- PARI (tabela 5.1) ----------
UWAGI_51 = {"-4": "tylko certyfikat Arb (bez PARI przy T = 10³); Z_Q = 4ζ(s)L(s, χ₋₄) (ULTRAPLAN §9.2a)",
            "-8": "tylko certyfikat Arb (bez PARI przy T = 10³); Z_Q = 2ζ(s)L(s, χ₋₈)"}
def pari(D, T):
    fn = "out/z3_pari_wer_D%s_T%d.txt" % (D, T)
    if not os.path.exists(fn): return None
    WEJSCIA.append(fn)
    s = open(fn, encoding="utf-8", errors="replace").read()
    m_tot = re.search(r"N_tot \(winding\) = [0-9.]+ / [0-9.]+ -> (\d+)", s)
    m_lz = re.search(r"N_on \(lfunzeros\) = (\d+)", s)
    m_li = re.search(r"lista Arb: na prostej (\d+) \(potwierdzone zmiana znaku lfunhardy: (\d+), NIE: (\d+)\); poza prosta \(Re>1/2\) (\d+) \(potwierdzone Newtonem: (\d+), NIE: (\d+)\)", s)
    m_mx = re.search(r"max \|rho_PARI - rho_Arb\| = ([0-9.]+) ?E(-?\d+)", s)
    m_zg = re.search(r"ZGODNOSC: (TAK|NIE)", s)
    if not (m_tot and m_li): return dict(blad="nie udało się odczytać %s" % fn)
    return dict(n_tot=int(m_tot.group(1)), lfunzeros=int(m_lz.group(1)) if m_lz else None,
                on=int(m_li.group(1)), on_ok=int(m_li.group(2)), on_nie=int(m_li.group(3)),
                par=int(m_li.group(4)), par_ok=int(m_li.group(5)), par_nie=int(m_li.group(6)),
                maxd=float(m_mx.group(1)) * 10.0 ** int(m_mx.group(2)) if m_mx else None,
                zg=m_zg.group(1) if m_zg else "?", plik=fn)

# ---------- bloki ----------
ZAKRES = {"5.1": "cały prostokąt [1 − σ_R, σ_R] × [0.05, %d] (wiersz „# WYNIK” dziennika; konwencja §2.2); PARI z `out/z3_pari_wer_D<D>_T%d.txt`" % (T, T),
          "5.8": "r (dane), P(d_skel < ¼), z_cos — stałe pasmo Im s ∈ (10², 10³] narzędzia kod/z6b_heurystyka.py (niezależne od pasma przebiegu Z7); t₁ = π√|D| (wzór); t_off,1 i n_< — cała lista zer 0 < Im s ≤ 1000 (listy T = 10³ z kod/z6b_heurystyka.py, niezależnie od T przebiegu Z7)"}
def naglowek(id_):
    zakres = ZAKRES.get(id_, "pasmo Im s ∈ %s" % PASMO)
    return ("<!-- Z8TAB %s -->\n*Źródło: %s (%s; T = %d); zakres: %s; generator kod/z8_tabele.py — blok generowany, nie edytować ręcznie.*\n\n"
            % (id_ + SUF, JSON, META["data"], T, zakres))
def stopka(id_): return "<!-- /Z8TAB %s -->\n" % (id_ + SUF)
def tabela(kol, wiersze):
    out = ["| " + " | ".join(esc(k) for k in kol) + " |", "|" + "---|" * len(kol)]
    for w in wiersze:
        assert len(w) == len(kol), (len(w), len(kol), w[0])
        for x in w: assert "\n" not in str(x), ("znak nowej linii w komórce", str(x)[:80])
        out.append("| " + " | ".join(esc(x) for x in w) + " |")
    for row in [out[0]] + out[2:]:   # recenzja 28.10 poz. 1 / weryfikacja: liczba nieescapowanych „|” i brak podwójnego escapowania w GOTOWYM wierszu
        assert "\\\\|" not in row, ("podwójne escapowanie", row[:80])
        assert len(re.split(r"(?<!\\)\|", row[1:-1])) == len(kol), ("liczba komórek", row[:80])
    return "\n".join(out) + "\n\n"

BLOKI = {}

# 5.1 zliczenia
w = []; maxd = []; pari_formy = []; pari_zle = []
for D, f in F.items():
    n_off = f["n_off_csv"]
    p = pari(D, T)
    if p is None: uw = UWAGI_51.get(D, "tylko certyfikat Arb (brak pliku PARI)")
    elif "blad" in p: uw = p["blad"]; OSTRZ.append(uw)
    else:
        uw = "%d/%d, %d/%d" % (p["on_ok"], p["on"], p["par_ok"], p["par"])
        zle = (p["on"] != f["n_on_csv"] or p["par"] != n_off // 2 or p["on_nie"] or p["par_nie"] or p["n_tot"] != f["n_tot_csv"])
        if zle:
            uw += " **[NIEZGODNE z Arb: PARI N_tot %d, lista %d/%d, NIE %d/%d]**" % (p["n_tot"], p["on"], p["par"], p["on_nie"], p["par_nie"])
            OSTRZ.append("5.1: PARI niezgodne z Arb dla %s" % D); pari_zle.append(D)
        dop = []
        if p["lfunzeros"] is not None and p["lfunzeros"] != p["on"]:
            dop.append("lfunzeros %d: bliska para pominięta" % p["lfunzeros"] if (not zle and p["lfunzeros"] < p["on"]) else "lfunzeros %d ≠ N_on" % p["lfunzeros"])
        if int(D) % 4 != 0: dop.append("forma główna %s" % forma_glowna(D))
        if dop: uw += " (" + "; ".join(dop) + ")"
        if p["maxd"] is not None: maxd.append((p["maxd"], D))
        pari_formy.append(D)
    cert = "" if f.get("cert_min") == 1 else " **[BEZ PEŁNEGO CERTYFIKATU]**"
    w.append([Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_tot_csv"], f["n_on_csv"], n_off, n_off // 2, f["n0"], uw + cert])
txt = tabela(["D", "h", "zbiór", "N_tot", "N_on", "N_off", "pary", "N_0", "PARI: zera potwierdzone (na prostej / pary)"], w)
if maxd and not pari_zle:
    m = max(maxd)
    txt += ("N_tot z windingu PARI identyczne z Arb dla %d form (%s) i każde zero listy Arb potwierdzone (lfunhardy na prostej, Newton poza prostą); max \\|ρ_PARI − ρ_Arb\\| = %s (%s; nierówność ≤ %s dla wszystkich form).\n"
            % (len(pari_formy), ", ".join(Dmd(x) for x in pari_formy), sci_n(m[0]), Dmd(m[1]), sci_up(m[0])))
elif pari_zle:
    txt += "**UWAGA: niezgodność PARI/Arb dla %s — patrz komórki.**\n" % ", ".join(Dmd(x) for x in pari_zle)
BLOKI["5.1"] = txt

# 5.2 P1a
w = []
for D, f in F.items():
    if "p1a" not in f: continue
    row = [Dmd(D), ZB.get(f["zbior"], f["zbior"])]
    for s1 in ("0.6", "0.7", "0.8", "0.9", "1.0"):
        q = f["p1a"][s1]
        row.append("%d vs %s ± %s (z %s)" % (q["n"], fx(q["exp"], 1), fx(q["se"], 1), fx(q["z"], 1, True)))
    w.append(row)
txt = tabela(["D", "zbiór", "Re > 0.6", "Re > 0.7", "Re > 0.8", "Re > 0.9", "Re > 1.0 (D–H)"], w)
txt += "Komórka: n (zera z Re ρ > σ₁ w paśmie) vs oczekiwana liczba c⁺(σ₁)·(b − a) z M1-BJ ± jej błąd MC; z = (n − exp)/√(max(exp, ½) + se²) (kod/z2_test_u.py) — błąd Poissona zliczenia i błąd modelu łącznie, więc z ≠ (n − exp)/se.\n"
BLOKI["5.2"] = txt

# 5.3 P1b / P7
w = []
for D, f in F.items():
    if f["h"] < 2: continue
    w.append([Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), fx(f["f"]), fx(f["se_f"]), fx(f["boot"]["100.0"]["f"]), fx(f["f_RM"]), fx(f["delta_f"], 4, True),
              fx(f["z_f"], 2, True), tz(f.get("trend")), tz(f.get("trend_f"))])
txt = tabela(["D", "h", "zbiór", "f", "σ_z2", "σ_boot(100)", "f_RM", "Δ", "z_z2", "trend Δ (z)", "trend f (z)"], w)
kl = [k for k in HOLM if k.startswith("P1b")]
if kl:
    ist = [(D, ph) for D, p, ph in HOLM[kl[0]] if ph is not None and ph == ph and ph < ALFA]
    txt += "Holm (%s; m = %d, α = %.4f): istotne %s.\n" % (rodzina(kl[0]), m_rodz(kl[0]), ALFA,
            ", ".join("%s (p_Holm = %s, Δ %s 0)" % (Dmd(D), p_md(ph), "<" if F[str(D)]["delta_f"] < 0 else ">") for D, ph in ist) if ist else "żadna")
BLOKI["5.3"] = txt

# 5.4 P2
def w54(D, f, etyk):
    q = f.get("y_q") or []; bon = BONF.get(D)      # pola ks_* i kwartyle tylko przy n_y ≥ 10 (kod/z7_analiza.py) — inaczej „—”
    return [Dmd(D) + etyk, f["n_y"], "/".join(fx(x, 2) for x in q) if q else "—", fx(f.get("y_med_RM"), 2), fx(f.get("ks_D"), 3), p_md(f.get("ks_p")),
            f.get("ks_kier", "—"), p_md(bon) if bon is not None else "—"]
w = []
for D, f in F.items():
    if f["zbior"] == "potwierdzajacy" and f["h"] == 2: w.append(w54(D, f, ""))
for D, f in F.items():
    if f["zbior"] == "potwierdzajacy" and f["h"] != 2: w.append(w54(D, f, " (opis, h = %d)" % f["h"]))
for D, f in F.items():
    if f["zbior"] == "eksploracyjny": w.append(w54(D, f, " (ekspl.)"))
for D, f in F.items():
    if f["zbior"] == "P9": w.append(w54(D, f, " (P9, opis)"))
BLOKI["5.4"] = tabela(["D", "n (pary)", "kwartyle y (dane)", "mediana M1-RM", "KS D", "p", "kierunek", "Bonferroni m = 6"], w)

# 5.5 P3
w = []
def w55(D, q, etyk):
    los = "%s / %s" % (fx(q["los_med"], 3), fx(q["los_gt5"], 4))
    mod = "%s / %s" % (fx(q["mod_med"], 3), fx(q["mod_gt5"], 4)) if q["mod_med"] is not None else "—"
    return [Dmd(D) + etyk, q["n"], fx(q["med"], 3), "0" if q["p_gt5"] == 0 else fx(q["p_gt5"], 4), los, mod,
            p_md(q["ks_p"]) if q["ks_p"] is not None else "—"]
for D in sorted(P3, key=lambda x: -int(x)):
    if P3[D]["zbior"] == "potwierdzajacy": w.append(w55(D, P3[D], ""))
for D in sorted(P3, key=lambda x: -int(x)):
    if P3[D]["zbior"] != "potwierdzajacy": w.append(w55(D, P3[D], " (%s)" % ZB.get(P3[D]["zbior"], P3[D]["zbior"])))
BLOKI["5.5"] = tabela(["D", "n (pary)", "mediana d", "P(d > ½)", "losowe: mediana / P(d > ½)", "model: mediana / P(d > ½)", "KS p"], w)

# 5.6 P4 / P9
w = []
for D, f in F.items():
    sb = fx(f["boot"]["100.0"]["r"])
    if "r_RM" in f:
        w.append([Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_r"], fx(f["r"]), fx(f["se_r"]), fx(f["se_r_ac"]), sb, fx(f["r_RM"]),
                  fx(f["kappa"], 4, True), fx(f["z_r"], 2, True), fx(f["z_r_ac"], 2, True),
                  "%s / %s" % (fx(f["p_lt5"], 4), fx(f["p_lt5_RM"], 4)), fx(f["rho1"], 2, True)])
    elif f["h"] == 1:
        w.append([Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_r"], fx(f["r"]), fx(f["se_r"]), fx(f["se_r_ac"]), sb,
                  "(0.419 ± 0.01)", "—", "—", "—", fx(f["p_lt5"], 4), fx(f["rho1"], 2, True)])
    else:
        OSTRZ.append("5.6: %s (h = %d) bez modelu M1-RM" % (Dmd(D), f["h"]))
        w.append([Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_r"], fx(f["r"]), fx(f["se_r"]), fx(f["se_r_ac"]), sb,
                  "—", "—", "—", "—", fx(f["p_lt5"], 4), fx(f["rho1"], 2, True)])
txt = tabela(["D", "h", "zbiór", "n_r", "r", "σ_z2", "σ_AC", "σ_boot(100)", "r_RM", "κ", "z_z2", "z_AC", "P(s<½) dane / RM", "ρ₁"], w)
cz = []
for klucz in AGR:
    zb, h = klucz.split("|")[1:]
    a = AGR[klucz]
    cz.append("%s h = %s (k = %d: %s): Stouffer %s (%s), κ̄ = %s ± %s" % (
        ZB.get(zb, zb), h, a["k"], ", ".join(Dmd(x) for x in a["formy"]), fx(a["stouffer"], 2, True), fx(a["stouffer_ac"], 2, True),
        fx(a["kappa_u"], 4, True), fx(a["sigma_u"])))
txt += "Agregaty (T3; Stouffer z σ_z2, w nawiasie z σ_AC; κ̄ nieważone ± √Σσ²/k): " + "; ".join(cz) + ".\n\n"
hol = []
for k in HOLM:
    if not k.startswith("P4") and not k.startswith("P9"): continue
    ist = [(D, ph) for D, p, ph in HOLM[k] if ph is not None and ph == ph and ph < ALFA]
    hol.append("%s (m = %d): %s" % (rodzina(k), m_rodz(k), ", ".join("%s (p_Holm = %s)" % (Dmd(D), p_md(ph)) for D, ph in ist) if ist else "żadna"))
txt += "Holm (α = %.4f): " % ALFA + "; ".join(hol) + ".\n"
BLOKI["5.6"] = txt

# 5.7 M2 / M2′
w = []
for k, m in M2.items():
    w.append([Dmd(m["D"]), str(m["tryb"]).replace("'", "′"), "%d (%d)" % (m["k"], m["k_cert"]), fx(m["r_sur"]), fx(m["f_sur"]), fx(m["fpas_sur"]), fx(m.get("p1_sur", m["p1"]), 3),
              fx(m["kappa_sur"], 4, True), fx(m["kappa"], 4, True), fx(m["r_sig"]), fx(m["r_z"], 2, True), fx(m["fpas_z"], 2, True),
              fx(m.get("p1_z"), 2, True)])
BLOKI["5.7"] = tabela(["D", "tryb", "k (z cert.)", "r_sur", "f_sur", "f_pas,sur", "P(Re s > 1)_sur", "κ_sur", "κ", "σ(Q, sur)", "z(r)", "z(f_pas)", "z(P(Re s > 1))"], w) \
    if w else "*(brak wpisów M2/M2′ w %s)*\n\n" % JSON

# 5.8 Z6b
for D, f in F.items():
    if f["h"] >= 2 and D not in Z6B:
        OSTRZ.append("Z6b: brak wpisu dla %s (h = %d) — uruchomić `python kod/z6b_heurystyka.py szkielet %s` i ponownie kod/z7_analiza.py" % (Dmd(D), f["h"], D))
w = []
for D in sorted(Z6B, key=lambda x: -int(x)):
    q = Z6B[D]; zbz = zbior_z6b(D, F.get(D, {}).get("zbior", "?")); tx = z6b_txt(q)
    w.append([Dmd(D), q["h"], zbz, fx(q["r_skel"], 3), fx(q["r_dane"], 4), fx(q["p_lt25"], 2 if tx else 3), fx(q["z_cos"], 2, True), fx(q["t1"], 1),
              fx(q["t_off1"], 1), q["n_lt"]])
txt = tabela(["D", "h", "zbiór (Z6b)", "r_skel", "r (dane)", "P(d_skel < ¼)", "z_cos", "t₁", "t_off,1", "n_<"], w)
txt += "r (dane) w 5.8 (kod/z6b_heurystyka.py, r_stat) liczone z surowych odstępów Δt bez skali L_t; r w 5.6 (§2.3, kod/z2_test_u.py) ze skalą L(t)/π w lewym zerze odstępu; różnica ≤ 6.1·10⁻⁵ (np. −20: 0.5218 wobec 0.5219; weryfikacja 28.10 z CSV), bez wpływu na wnioski.\n"
BLOKI["5.8"] = txt

# 5.10 werdykty
ROZSTRZYGA = [("P1a U", "K2 (T = 10⁴, −20/−24/−84)"), ("P1b", "—"),
              ("P2 U (a)", "K11 (T = 10⁴ zbioru potwierdzającego h = 2 daje m = 6; tekst CZEKA narzędzia Z7 mówi „K2” — do poprawy w kod/z7_analiza.py)"),
              ("P2 U (b)", "K11 (jw.)"), ("P2 U (c)", "K11 (jw.)"),
              ("P4 U klauzula r", "— (zbiór potwierdzający kompletny dla T = 10³; T = 10⁴ dla h ≤ 4 w K11)"),
              ("P4 U klauzula P(s<½)", "interpretacja łącznie z P9 (ULTRAPLAN §11.5)"), ("P4 U klauzula T", "K11 (jw.)"), ("P3 U", "—"),
              ("P7 U (a)", "K11 (jw.)"), ("P7 U (b)", "K11 (jw.)"), ("P9 (1)", "K4"), ("P9 (2)", "K7"), ("P9 (3)", "K3"), ("P9 (4)", "K4"),
              ("P9 (5)", "—"), ("P9 (6)", "K2"), ("P9 (7)", "K6"), ("P9 (7′)", "K6b"), ("P9 U", "K3–K7"), ("Z6b-1", "K3–K7"),
              ("Z6b-2", "komplet 21 form (K3–K7)"), ("Z6b-3", "—"), ("Z6b-4", "K3, K4, K7"), ("Z6b-5′", "K4, K7"), ("U(Z6b)", "K4, K7"),
              ("P5, P6, P8", "K5, K11")]
def rozstrzyga(test):
    kand = [(len(p), r) for p, r in ROZSTRZYGA if test.startswith(p)]
    if not kand: OSTRZ.append("5.10: brak w słowniku ROZSTRZYGA: %s" % test[:60]); return "?"
    return max(kand)[1]
w = []
for x in WER:
    roz = rozstrzyga(x["test"]); opis = ladnie(x["opis"]) if x["opis"] else "—"
    if roz.startswith("K11") and "K2" in x["stan"]:
        opis += " [„K2” w kolumnie Stan to tekst narzędzia Z7 — właściwy krok: K11, ostatnia kolumna]"
    w.append([ladnie(x["test"]), ladnie(x["stan"]), opis, roz])
BLOKI["5.10"] = tabela(["Klauzula (rejestracja B §3 w sformułowaniu narzędzia Z7 — część klauzul to parafrazy, np. wybór σ)", "Stan " + META["data"][:10] + " (pośredni)", "Opis (tekst narzędzia)", "Co rozstrzyga (słownik generatora)"], w)

# ---------- Dodatek C: tabele pełne (K10 cz. 3, 28.10.2026; odpowiedniki T1–T4, T7, T8 i nagłówka narzędzia Z7; decyzja K10-7) ----------
BK = [str(float(META["blok"]) / k) for k in (1, 2, 4)]        # klucze bootstrapu w JSON ("100.0", "50.0", "25.0")
BKS = "/".join("%g" % float(b) for b in BK); B0 = "%g" % float(BK[0])
ZAKRES.update({"C.1": "pasmo Im s ∈ %s (N_0 z paska |Im s| ≤ 0.05 całego przebiegu)" % PASMO,
               "C.3": "bloki szerokości %s na paśmie Im s ∈ %s (krawędzie w nagłówku tabeli)" % (B0, PASMO),
               "C.6": "jak 5.7 — Z_Q w [1 − σ_R, σ_R] × [0.05, %d] (jak 5.1); Z_sur i Z_sur′ w prostokącie [−2, 3] × [0.05, %d] (N_tot,sur; NUMERYCZNE z certyfikatem Arb w tym prostokącie, bez dowodu braku zer poza nim, bez PARI i bez drugiej implementacji); statystyki w paśmie Im s ∈ %s (kod/m2_porownaj.py)" % (T, T, PASMO),
               "C.7": ZAKRES["5.8"],
               "C.8": "parametry przebiegu narzędzia Z7 (pole „meta” JSON) i kontrola 2 (odtworzenie `out/z2_test_D<D>_T%d.txt`)" % T})
def boot3(f, co, n=4): return "/".join(fx(f["boot"][b][co], n) for b in BK)
def zbior_pelny(zb): return zb.replace("potwierdzajacy", "potwierdzający")

# C.1 pasmo: zliczenia, f, trend, y (T1)
w = []
for D, f in F.items():
    model = "f_RM" in f
    row = [Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_tot"], f["n_off"], f["n_par"], f["n_gt1"], "?" if f["n0"] is None else f["n0"],
           fx(f["f"]), fx(f["se_f"]), boot3(f, "f")]
    row += ([fx(f["f_RM"]), fx(f["delta_f"], 4, True), fx(f["z_f"], 2, True), fx(f["z_f_boot"], 2, True), p_md(f["p_f"]), tz(f.get("trend")), tz(f.get("trend_f"))]
            if model else ["—"] * 7)
    row += (["/".join(fx(x, 2) for x in f["y_q"]) + " (%d)" % f["n_y"], fx(f["boot"][BK[0]]["y50"], 2), fx(f["y_med_RM"], 2) if model else "—"]
            if f["n_y"] else ["— (0)", "—", "—"])
    w.append(row)
txt = tabela(["D", "h", "zbiór", "N_tot", "N_off", "pary", "Re > 1", "N_0", "f", "σ_z2", "σ_boot(%s)" % BKS, "f_RM", "Δ", "z_z2", "z_boot", "p(σ_z2)",
              "trend Δ (z)", "trend f (z)", "y q25/q50/q75 (n)", "σ_boot(q50)", "mediana y M1-RM"], w)
txt += ("N_tot, N_off, pary, Re > 1 — zliczenia w paśmie (5.1 podaje cały prostokąt); N_off = 2·pary (zero ρ i odbicie 1 − ρ̄ liczone jako dwa zera, §2.2); N_0 — pasek |Im s| ≤ 0.05 "
        "całego przebiegu (nie wchodzi do N_tot); σ_z2 = 2√pary/N_tot (rejestracja), σ_boot — bootstrap po blokach %s (NB = %d, ziarno numpy default_rng([%d, |D|]) na formę); "
        "f_RM i mediana y M1-RM — przewidywania modelu M1-RM zagregowane po paśmie z wagą gęstości zer po t jak w kod/z2_test_u.py (docstring; B §4 dopisek 28.10 (i); "
        "komórki out/m1_rm.json i out/m1_rm_P9.json); Δ = f − f_RM, "
        "z_z2 = Δ/σ_z2, z_boot = Δ/σ_boot(%s), p dwustronne z z_z2; trend = nachylenie OLS ważonej 1/σ² po blokach %s podzielone przez jego błąd (wartości blokowe i nachylenia "
        "w C.3); y = (Re ρ − ½)·L_t dla par (n = pary), σ_boot(q50) — bootstrap mediany y po blokach %s; h = 1 bez modelu M1-RM (kontrola); ekspl. = eksploracyjny, "
        "potw. = potwierdzający.\n" % (BKS, META["NB"], META["seed"], B0, B0, B0))
BLOKI["C.1"] = txt

# C.2 odstępy zer na prostej (T2)
HALL = {}
for k in HOLM:
    if k.startswith("P4/P9"): HALL = {int(D): ph for D, p, ph in HOLM[k]}
if not HALL: OSTRZ.append("C.2: brak rodziny „P4/P9 κ” w JSON — kolumna p_Holm (inf.) pusta")
w = []
for D, f in F.items():
    row = [Dmd(D), f["h"], ZB.get(f["zbior"], f["zbior"]), f["n_r"], fx(f["r"]), fx(f["se_r"]), fx(f["se_r_ac"]), boot3(f, "r")]
    sig5 = "%s / %s" % (boot3(f, "p_lt5"), fx(f["se_p5_binom"]))
    if "r_RM" in f:
        row += [fx(f["r_RM"]), fx(f["kappa"], 4, True), fx(f["z_r"], 2, True), fx(f["z_r_ac"], 2, True), fx(f["z_r_boot"], 2, True), p_md(f["p_r"]),
                p_md(HALL.get(int(D))), "%s / %s" % (fx(f["p_lt5"]), fx(f["p_lt5_RM"])), fx(f["d_p5"], 4, True), sig5,
                "%s / %s" % (fx(f["z_lt5"], 2, True), fx(f["z_lt5_min"], 2, True))]
    elif f["h"] == 1:
        row += ["(0.419 ± 0.01)", "—", "—", "—", "—", "—", "—", fx(f["p_lt5"]), "—", sig5, "—"]
    else:
        OSTRZ.append("C.2: %s (h = %d) bez modelu M1-RM" % (Dmd(D), f["h"]))
        row += ["—"] * 11
    row += [fx(f["rho1"], 3, True), fx(f["rho2"], 3, True), fx(f["E_s"], 3)]
    w.append(row)
txt = tabela(["D", "h", "zbiór", "n_r", "r", "σ_z2", "σ_AC", "σ_boot(%s)" % BKS, "r_RM", "κ", "z_z2", "z_AC", "z_boot", "p(σ_z2)", "p_Holm (inf.)",
              "P(s<½) dane / RM", "ΔP(s<½)", "σ_P: boot %s / dwum." % BKS, "z_ΔP(boot) / z_min", "ρ₁", "ρ₂", "E s"], w)
txt += ("κ = r − r_RM; σ_z2 = std(r_i)/√n_r (ddof = 0) — wzór, którym policzono liczby „Pochodzenie” rejestracji P9 (tekst P9 mówi „błąd z bloków po 100”; B §4 dopisek "
        "28.10 (i)); σ_AC = σ_z2·√max(1 + 2ρ₁ + 2ρ₂, ¼), ρ₁, ρ₂ — autokorelacje ciągu r_i dla przesunięć 1 i 2 (sąsiednie r_i dzielą odstęp); σ_boot — bootstrap po blokach; "
        "z_z2/z_AC/z_boot = κ/σ (z_boot przy σ_boot(%s)); p dwustronne z z_z2; p_Holm (inf.) — rodzina informacyjna „P4/P9 κ (wszystkie formy z modelem)” jak kolumna p_Holm "
        "tabeli T2 narzędzia Z7 (rodziny z rejestracji w C.4); ΔP(s<½) = P(s<½) − P_RM, z_ΔP(boot) = ΔP/σ_boot(%s), z_min = ΔP/max(σ_boot %s, σ dwumianowa), σ dwumianowa = "
        "√(P̂(1 − P̂)/n_odstępów) przy założeniu niezależności odstępów — klauzulę P4 U „P(s<½) poza 3σ” narzędzie Z7 rozstrzyga przy z_min (interpretacja, B §4 dopisek 28.10 (iii) "
        "i ULTRAPLAN §11.5, nie reguła rejestracji; 5.10); E s — średni odstęp kolejnych zer na prostej w jednostkach π/L_t w paśmie (≈ 1 dla h = 1; dla h ≥ 2 większy, bo zera "
        "poza prostą nie wchodzą do odstępów); r_RM, P_RM — przewidywania M1-RM zagregowane po paśmie z wagą gęstości zer po t jak w kod/z2_test_u.py (B §4 dopisek 28.10 (i); "
        "komórki out/m1_rm.json i out/m1_rm_P9.json); h = 1: model N = 13 z "
        "B §3 P4 (0.419 ± 0.01) zamiast M1-RM; ekspl. = eksploracyjny, potw. = potwierdzający.\n" % (B0, B0, BKS))
BLOKI["C.2"] = txt

# C.3 wartości blokowe Δ i f (trend P1b (b) / P7)
NBL = int(round((B_ - A) / float(META["blok"])))
kraw = [A + i * float(META["blok"]) for i in range(NBL + 1)]
PELNE_BLOKI = NBL <= 12          # recenzja K10 cz. 3 poz. 16: pasmo (10³, 10⁴] (90 bloków) — tylko liczba bloków, nachylenie i z
kol3 = (["D"] + ["(%g, %g]" % (kraw[i], kraw[i + 1]) for i in range(NBL)] if PELNE_BLOKI else ["D", "bloki (n)"]) + ["nachylenie·10⁴ ± se (na jednostkę t)", "z"]
C3_LUKI = []
def wiersze_blokow(klucz, n, sign):
    w = []
    for D, f in F.items():
        t = f.get(klucz)
        if not t: continue
        luka = len(t["bloki"]) != NBL
        if luka:   # poz. 17: JSON nie zapisuje środków bloków, więc przy luce (blok z N_tot < 20) przypisanie do krawędzi jest nieznane — wiersz bez wartości
            C3_LUKI.append("%s (%s: %d bloków zamiast %d)" % (Dmd(D), klucz, len(t["bloki"]), NBL))
            OSTRZ.append("C.3: %s ma dla %s %d bloków zamiast %d (bloki z N_tot < 20 pominięte — przypisanie do krawędzi nieznane, wiersz bez wartości)" % (Dmd(D), klucz, len(t["bloki"]), NBL))
        if PELNE_BLOKI: bl = ["—"] * NBL if luka else [fx(x, n, sign) for x in t["bloki"]]
        else: bl = [len(t["bloki"])]
        w.append([Dmd(D)] + bl + [mi("%+.2f ± %.2f" % (t["slope"] * 1e4, t["se"] * 1e4)), fx(t["z"], 2, True)])
    return w
txt = "Δ = f − f_RM po blokach (P1b (b)):\n\n" + tabela(kol3, wiersze_blokow("trend", 4, True))
txt += "f po blokach (P7 — nachylenie odsetka):\n\n" + tabela(kol3, wiersze_blokow("trend_f", 4, False))
txt += ("Nachylenie i jego błąd z OLS ważonej 1/σ_z2² (σ_z2 bloku) względem środka bloku t (jednostka: na jednostkę t, pomnożone przez 10⁴); z = nachylenie/se "
        "(kolumny „trend” w C.1 i 5.3); bloki z N_tot < 20 są pomijane%s; formy bez modelu M1-RM (h = 1) nie mają trendu Δ ani f w narzędziu Z7. "
        "Wartości opisowe (D2) w paśmie %s: rejestracja P7 dotyczy pasma (10³, 10⁴] (B §3 P7), a klauzula P1b U (b) ocenia nachylenie Δ po blokach bootstrapem "
        "(B §3 P1b U (b)), a B §3 P1b N mówi: trend dla |D| ≥ 120 wymaga ≥ 5 bloków po ≥ 10³ zer, czyli T = 10⁴ — 9 bloków po 100 w tym paśmie nie jest "
        "zarejestrowanym testem trendu; z w tej tabeli to formalne z OLS; f malejące z t oznacza rosnący odsetek zer na prostej (kierunek klauzuli P7 U (a); "
        "przewidywanie P7 mówi o odsetku na prostej malejącym z T dla |D| ≥ 120).%s\n"
        % (" (w tym przebiegu: %s)" % ", ".join(C3_LUKI) if C3_LUKI else " (w tym przebiegu nie wystąpiło)", PASMO,
           "" if PELNE_BLOKI else " Przy %d blokach wartości blokowe pominięte (tylko liczba bloków, nachylenie i z)." % NBL))
BLOKI["C.3"] = txt

# C.4 rodziny Holma i Bonferroni P2 (T4)
def tak_nie(p, prog): return "—" if p is None or p != p else ("tak" if p < prog else "nie")
w = []
for k in HOLM:
    for D, p, ph in HOLM[k]:
        w.append([rodzina(k), m_rodz(k), Dmd(D), p_md(p), p_md(ph), "α = %.4f" % ALFA, tak_nie(ph, ALFA),
                  F[str(D)].get("ks_kier", "—") if k.startswith("P2") else "—"])
for D in BONF:
    w.append(["P2 Bonferroni formy × pasma (rejestracja P2 U (a); m = 6 = 3 formy × 2 pasma; ten blok: pasmo %s)" % PASMO, 6, Dmd(D), p_md(F[D]["ks_p"]), p_md(BONF[D]),
              "10⁻³", tak_nie(BONF[D], 1e-3), F[D].get("ks_kier", "—")])
m_P4 = next((m_rodz(k) for k in HOLM if k.startswith("P4 κ")), "?"); m_P9 = next((m_rodz(k) for k in HOLM if k.startswith("P9 κ")), "?")
if "?" in (m_P4, m_P9): ostrz("C.4: brak rodziny „P4 κ” lub „P9 κ” w JSON (m = ?)")
PASMO_T4 = "pasmo (10³, 10⁴] dojdzie w K11; " if PASMO == "(10², 10³]" else "pasmo (10², 10³] w przebiegu K9; "
txt = tabela(["rodzina (nazwa narzędzia Z7)", "m", "D", "p", "p skorygowane", "próg", "p skor. < próg", "kierunek (KS y)"], w)
txt += ("Holm (step-down): p uporządkowane rosnąco p_(1) ≤ … ≤ p_(m), p_Holm(i) = min(1, max_{j ≤ i} (m − j + 1)·p_(j)); α = 2Φ(−3) = %.4f (dwustronne 3σ, próg "
        "rejestracji „poza 3σ”). Bonferroni P2: 6·p (formy × pasma = 6 z rejestracji P2 U (a); %spróg 10⁻³ po korekcie). Rodziny "
        "oznaczone „informacyjna” nie wchodzą do werdyktów (B §4 dopisek 28.10). Rodziny Holma z rejestracji (B §4 dopisek 28.10 (ii)): P4 κ (potwierdzający h = 2; "
        "m = %s z 3 form zbioru) i P9 κ (nowa próbka; m = %s z 12 form — przy m < 12 p skorygowane są dolnymi ograniczeniami wartości końcowych; reguły P9 (1)–(7′) i U "
        "liczone dosłownie, bez korekty). Dla P2 rejestracja przewiduje Bonferroniego m = 6 (ostatnie wiersze); wiersze Holma „P2 KS (potwierdzający h = 2)” (m = 3) "
        "są dodatkiem narzędzia Z7.\n" % (ALFA, PASMO_T4, m_P4, m_P9))
BLOKI["C.4"] = txt

# C.5 agregaty κ (T3)
w = []
for klucz in AGR:
    zb, h = klucz.split("|")[1:]; a = AGR[klucz]
    w.append([zbior_pelny(zb), h, a["k"], ", ".join(Dmd(x) for x in a["formy"]), fx(a["stouffer"], 2, True), fx(a["stouffer_ac"], 2, True),
              "%s ± %s" % (fx(a["kappa_u"], 4, True), fx(a["sigma_u"])), "%s ± %s" % (fx(a["kappa_w"], 4, True), fx(a["sigma_w"]))])
txt = tabela(["zbiór", "h", "k", "formy", "Stouffer (σ_z2)", "Stouffer (σ_AC)", "κ̄ nieważone ± √Σσ²/k", "κ̄ ważone 1/σ² ± σ"], w)
txt += ("Stouffer = Σz/√k (z = κ/σ_z2; druga kolumna z = κ/σ_AC); κ̄ nieważone ± √Σσ_z2²/k jak liczby rejestracji P9 (3), (4); ważone wagami 1/σ_z2²; "
        "„trening (post hoc)” = zbiory eksploracyjny i potwierdzający razem (nie wchodzi do werdyktów P9).\n")
BLOKI["C.5"] = txt

# C.6 M2 / M2′ pełne (T7)
w = []
for k, m in M2.items():
    dz = lambda p: "%s ± %s (%s)" % (fx(m[p + "_diff"], 4, True), fx(m[p + "_sig"]), fx(m[p + "_z"], 2, True))
    w.append([Dmd(m["D"]), str(m["tryb"]).replace("'", "′"), "%d (%d)" % (m["k"], m["k_cert"]), m["n_tot"], "—" if m.get("n0") is None else m["n0"],
              fx(m["r_Q"]), fx(m["r_sur"]), dz("r"), fx(m["fpas_Q"]), fx(m["fpas_sur"]), dz("fpas"), fx(m["f_Q"]), fx(m["f_sur"]), dz("f"),
              fx(m.get("p1_Q"), 3), fx(m.get("p1_sur", m["p1"]), 3), dz("p1") if "p1_diff" in m else "—",  # M2′ bez zer z Re s > 1: plik porównania nie ma wiersza P(Re>1)
 fx(m["kappa_sur"], 4, True), fx(m["kappa"], 4, True), str(m["plik"]).replace("\\", "/")])
txt = (tabela(["D", "tryb", "k (z cert.)", "N_tot,sur (k losowań)", "N_0,sur (k losowań)", "r_Q", "r_sur", "Δr ± σ (z)", "f_pas,Q", "f_pas,sur", "Δf_pas ± σ (z)",
               "f_Q", "f_sur", "Δf ± σ (z)", "P(Re s > 1)_Q", "P(Re s > 1)_sur", "ΔP ± σ (z)", "κ_sur", "κ", "plik"], w)
       if w else "*(brak wpisów M2/M2′ w %s)*\n\n" % JSON)
txt += ("Δ = Z_Q − Z_sur, σ² = σ_Q² + σ_sur² (σ_Q — bootstrap po blokach, NB = 2000, ziarno 20261019 w kod/m2_porownaj.py; σ_sur = max(rozrzut losowań/√k, bootstrap "
        "listy połączonej)), z = Δ/σ (kod/m2_porownaj.py, §4.3); N_tot,sur — suma po losowaniach w prostokącie [−2, 3] × [0.05, T]; N_0,sur — zera rzeczywiste "
        "surogatu z paska (M2′; B §5 (f) doprecyzowanie (ii)) — pole „n0” JSON, którego narzędzie Z7 dotąd nie wypełnia (uzupełnienie kod/z7_analiza.py przy K6b: "
        "wiersze „# Z_sur s=…” z N_0 w `out/m2_porownanie_D<D>_T<T>_sur2.txt`; do tego czasu „—”); mediana y porównania tylko w pliku `out/m2_porownanie_*.txt`; "
        "f_pas = (N_off − 2n₁)/(N_tot − 2n₁), n₁ = zera z Re s > 1 (bez nich i bez ich odbić — porównywalne z f formy Z_Q, która zer z Re s > 1 nie ma); "
        "P(Re s > 1) = 2n₁/N_off; r_Q liczone przez kod/m2_porownaj.py wewnątrz bloków na surowych Δt (stąd r_Q różni się od r w 5.6/C.2 o ≪ σ, uwaga T7); "
        "κ_sur = r_sur − r_RM, κ = r − r_RM (C.2); τ losowań z ziaren 1–5 (B §5 (f)); reguły (7), (7′) wymagają 5 losowań z certyfikatem (B §3 P9).\n")
BLOKI["C.6"] = txt

# C.7 Z6b z oknem (T8)
w = []
for D in sorted(Z6B, key=lambda x: -int(x)):
    q = Z6B[D]; zbz = zbior_z6b(D, F.get(D, {}).get("zbior", "?")); tx = z6b_txt(q)
    dt = None if q.get("t_off1") is None else (q["t_off1"] - q["t1"]) / q["okno"]
    w.append([Dmd(D), q["h"], zbz, fx(q["r_skel"], 3), fx(q["r_dane"], 4), fx(q["p_lt25"], 2 if tx else 3), fx(q["z_cos"], 2, True), fx(q["t1"], 1),
              fx(q["okno"], 1), fx(q.get("t_off1"), 1), fx(dt, 2, True), q["n_lt"], q.get("zrodlo", "?")])
txt = tabela(["D", "h", "zbiór (Z6b)", "r_skel", "r (dane)", "P(d_skel < ¼)", "z_cos", "t₁", "okno", "t_off,1", "(t_off,1 − t₁)/okno", "n_<", "źródło"], w)
txt += ("t₁ = π√|D|, okno = 2t₁^{1/3}; Z6b-1 (B §3 P9 uzupełnienie 24.10): pierwsza para poza prostą w t₁ ± okno, tj. |(t_off,1 − t₁)/okno| ≤ 1, i n_< = 0, gdzie "
        "n_< = liczba par poza prostą (każda liczona jednym zerem z Re s > ½) z t < t₁ − okno — kolumny podają liczby, werdykt klauzula po klauzuli w 5.10; "
        "t_off,1 „—” = brak zera poza prostą do T; r (dane) z surowych odstępów bez skali L_t (uwaga pod 5.8); źródło: json = out/z6b_heurystyka.json, "
        "txt = out/z6b_szkielet.txt (wpis trybu `szkielet`: r_skel 3, r (dane) 4, P(d_skel < ¼) 2, z_cos 2, t₁ i t_off,1 1 cyfra — tyle podaje plik, stąd "
        "(t_off,1 − t₁)/okno jest tam przybliżone do ok. ±0.02; etykieta „txt (2 cyfry)” pochodzi z narzędzia Z7).\n")
BLOKI["C.7"] = txt

# C.8 parametry przebiegu i kontrola 2
par = [["data przebiegu narzędzia Z7", META["data"]], ["pasmo (a, b]", PASMO], ["T", T],
       ["blok bootstrapu / NB / ziarno", "%s / %d / numpy default_rng([%d, |D|]) na formę" % (B0, META["NB"], META["seed"])],
       ["α (dwustronne 3σ)", "%.6f" % ALFA],
       ["konwencja zliczania", str(META["konwencja"]) + " (σ_R = 1.75 dla −4 i 2 dla −8 — §2.2, Dodatek B.2)"],
       ["python / numpy / scipy", "%s / %s / %s" % (META["python"], META["numpy"], META["scipy"])], ["czas przebiegu", "%.1f s" % META["czas_s"]],
       ["formy z certyfikatem T = %d w JSON" % T, "%d: %s" % (len(F), ", ".join(Dmd(D) for D in F))]]
txt = "Parametry przebiegu (pole „meta” JSON):\n\n" + tabela(["parametr", "wartość"], par)
w = []
for k in d.get("kontrola", []):
    nz = [str(x) for x in (k.get("niezgodne") or [])]
    if not nz: wyn = "ZGODNE"
    elif all(x.startswith(("POMINIĘTA", "BRAK")) for x in nz): wyn = "NIE WYKONANA: " + "; ".join(nz)
    else: wyn = "NIEZGODNE: " + "; ".join(nz)
    w.append([Dmd(k["D"]), k["plik"], wyn])
txt += ("Kontrola 2 narzędzia Z7 (odtworzenie każdej liczby `out/z2_test_D<D>_T%d.txt` z kod/z2_test_u.py dla form z modelem M1-RM); kontrola 1 (CSV wobec wiersza "
        "„# WYNIK” dziennika, parzystość par, N_0 z paska) jest wykonywana w kod/z7_analiza.py dla wszystkich %d form, a jej wynik to pole „ostrzezenia” JSON, "
        "które generator egzekwuje (ostrzeżenie blokuje `wstaw`):\n\n" % (T, len(F)))
txt += tabela(["D", "plik z2_test", "wynik"], w) if w else "*(brak pola „kontrola” w JSON)*\n\n"
txt += "Ostrzeżenia narzędzia Z7 (kontrola 1 i inne): %s.\n" % ("; ".join(map(str, d["ostrzezenia"])) if d.get("ostrzezenia") else "brak")
BLOKI["C.8"] = txt

# ---------- wyjście ----------
if OSTRZ: BLOKI["5.1"] += "**OSTRZEŻENIA generatora (wejście niekompletne lub niezgodne):** " + "; ".join(OSTRZ) + "\n"
def md5(fn): return hashlib.md5(open(fn, "rb").read()).hexdigest()[:12]
def blok(id_): return naglowek(id_) + BLOKI[id_] + stopka(id_)
calosc = ("# Bloki tabel §5 i Dodatku C rękopisu (generator kod/z8_tabele.py; źródło %s z %s; pasmo %s z wyjątkami w nagłówkach bloków — 5.1 cały prostokąt, 5.8 t₁/t_off,1/n_< cała lista; T = %d)\n"
          "# wygenerowano %s; python %s; md5 wejść: %s\n\n"
          % (JSON, META["data"], PASMO, T, time.strftime("%Y-%m-%d %H:%M"), sys.version.split()[0],
             ", ".join("%s %s" % (os.path.basename(f), md5(f)) for f in WEJSCIA)))
calosc += "\n".join("## %s\n%s" % (i, blok(i)) for i in BLOKI)
if OSTRZ: calosc += "\n## OSTRZEŻENIA\n" + "\n".join("- " + o for o in OSTRZ) + "\n"
open(OUT, "w", encoding="utf-8", newline="\n").write(calosc)
print("zapisano %s (%d bloków%s)" % (OUT, len(BLOKI), "; OSTRZEŻENIA: %d" % len(OSTRZ) if OSTRZ else ""))
for o in OSTRZ: print("  OSTRZEŻENIE:", o)

NUM = re.compile(r"[−-]?\d+(?:\.\d+)?(?:·10[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+|e[−-]?\d+)?")
def wiersze_tab(blk):
    out = {}; nt = 0
    for ln in blk.split("\n"):
        if not ln.startswith("|"): continue
        if ln.startswith("|---"): nt += 1; continue          # numer tabeli w bloku (C.3 ma dwie tabele o tych samych kluczach D)
        kom = [c.strip() for c in re.split(r"(?<!\\)\|", ln.strip().strip("|"))]
        klucz = re.sub(r"\s*\(.*", "", kom[0])
        if not re.match(r"[−\d]", klucz) and len(kom) > 2: klucz = kom[0] + " / " + kom[2]     # wiersze tekstowe (C.4): cała rodzina + D
        out.setdefault("%d:%s" % (nt, klucz), []).append(set(NUM.findall(" | ".join(kom[1:]))))
    return out

def znajdz(tekst, id_):
    return re.search(r"<!-- Z8TAB %s -->\n.*?<!-- /Z8TAB %s -->\n" % (re.escape(id_ + SUF), re.escape(id_ + SUF)), tekst, re.S)

if "porownaj" in ARGS or "wstaw" in ARGS:
    s = open(REKOPIS, encoding="utf-8", newline="").read()
    assert "\r" not in s, "CRLF w rękopisie — najpierw konwersja na LF"
    brak = []
    if "porownaj" in ARGS:
        for id_ in BLOKI:
            m = znajdz(s, id_)
            if not m: brak.append(id_); continue
            if m.group(0) == blok(id_): print("%s: IDENTYCZNY" % id_); continue
            st, nw = wiersze_tab(m.group(0)), wiersze_tab(BLOKI[id_])
            roz = 0
            for k in sorted(set(st) | set(nw)):
                if k not in st: print("  %s: wiersz %s tylko w nowym" % (id_, k)); roz += 1; continue
                if k not in nw: print("  %s: wiersz %s tylko w rękopisie" % (id_, k)); roz += 1; continue
                a = set().union(*st[k]); b = set().union(*nw[k])
                if a - b or b - a:
                    roz += 1
                    print("  %s: %s — w rękopisie, nie w nowym: %s; w nowym, nie w rękopisie: %s" % (id_, k, sorted(a - b), sorted(b - a)))
            esc_st, esc_nw = m.group(0).count("\\|"), BLOKI[id_].count("\\|")
            print("%s: RÓŻNY — %d wierszy z różnicami liczb (%d wierszy w rękopisie, %d w nowym)%s%s" % (id_, roz, len(st), len(nw),
                  "" if roz else " (zbiory liczb równe; różnica w kolejności komórek, escapowaniu lub tekście — sprawdź diff)",
                  "" if esc_st == esc_nw else "; UWAGA: liczba „\\|” różni się (%d wobec %d)" % (esc_st, esc_nw)))
    if "wstaw" in ARGS:
        if OSTRZ and OPT.get("force") != "1":
            print("STOP: wstaw przerwane — ostrzeżenia wejścia (wyżej); force=1 wymusza podmianę (bloki dostaną wiersz OSTRZEŻENIA)"); sys.exit(1)
        n = 0
        for id_ in BLOKI:
            m = znajdz(s, id_)
            if not m: brak.append(id_); continue
            s = s[:m.start()] + blok(id_) + s[m.end():]; n += 1
        assert "\r" not in s
        open(REKOPIS, "w", encoding="utf-8", newline="\n").write(s)
        print("wstawiono %d bloków do %s" % (n, REKOPIS))
    if brak: print("UWAGA: brak znaczników w rękopisie dla bloków: %s — pominięte" % ", ".join(sorted(set(brak))))

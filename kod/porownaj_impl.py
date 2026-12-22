"""Porownanie dwoch niezaleznych implementacji Z3 (B par.4, Weryfikacja):
implementacja 1 = PARI/GP lfunqf (kod/z3_pari.gp, bez certyfikatu),
implementacja 2 = Arb, rozklad rodzajowy (kod/zq_cert.c, certyfikat).
Uzycie (z katalogu glownego, Python Windows 3.12): python kod/porownaj_impl.py D T [nblok]
Czyta out/zq_cert_D{D}_T{T}_zeros.csv, out/z3_pari_D{D}_T{T}_{on,off}.txt.
Wypisuje: zgodnosc zer na prostej (kazde zero PARI w przedziale Arb i odwrotnie),
zgodnosc par poza prosta (|roznica| < 1e-8), statystyki blokowe N_on/N_off/odsetek
oraz rozklad (Re rho - 1/2) log T dla zer z Re rho > 1/2 (opis, P2 - tylko zbior
eksploracyjny, bez testu). Wynik dopisuje do out/porownanie_D{D}_T{T}.txt.
"""
import sys, csv, math, bisect

D = int(sys.argv[1]); T = sys.argv[2]; nblok = int(sys.argv[3]) if len(sys.argv) > 3 else 10
Tcut = float(sys.argv[4]) if len(sys.argv) > 4 else None
Tf = float(T)
pre = f"out/zq_cert_D{D}_T{T}"
on, off = [], []
for row in csv.DictReader(open(pre + "_zeros.csv", encoding="utf-8")):
    if row["typ"] == "on":
        on.append((float(row["im"]), float(row["err"]), int(row["cert"])))
    else:
        off.append((float(row["re"]), float(row["im"]), float(row["err"]), int(row["cert"])))
on.sort(); off.sort(key=lambda z: (z[1], z[0]))
ppre = f"out/z3_pari_D{D}_T{T}"
import os
have_pari = os.path.exists(ppre + "_on.txt")
pon = sorted(float(l) for l in open(ppre + "_on.txt", encoding="utf-8") if l.strip()) if have_pari else []
poff = sorted((tuple(map(float, l.split())) for l in open(ppre + "_off.txt", encoding="utf-8") if l.strip()), key=lambda z: z[1]) if have_pari else []

lines = []
def P(s): lines.append(s); print(s)

P(f"== D={D}, T={T}: Arb (cert) N_on={len(on)}, N_off={len(off)} ({sum(z[3] for z in off)} cert.); PARI N_on={len(pon)}, pary Newton={len(poff)} (N_off={2*len(poff)})")
# zera na prostej: dopasowanie
ons = [z[0] for z in on]
tol = 1e-6
unmatched_p = [t for t in pon if not any(abs(t - z[0]) <= z[1] + tol for z in on[max(0, bisect.bisect_left(ons, t) - 2):bisect.bisect_left(ons, t) + 2])]
pons = pon
unmatched_a = [z for z in on if not any(abs(t - z[0]) <= z[1] + tol for t in pons[max(0, bisect.bisect_left(pons, z[0]) - 2):bisect.bisect_left(pons, z[0]) + 2])]
if not have_pari: P("   (brak plikow PARI z trybu odkrywania - porownanie list w out/z3_pari_wer_D*_T*.txt)")
if have_pari: P(f"   zera na prostej: PARI bez pary w Arb: {len(unmatched_p)} {unmatched_p[:5]}; Arb bez pary w PARI: {len(unmatched_a)} {[z[0] for z in unmatched_a[:5]]}")
# zera poza prosta (Re > 1/2)
offr = [z for z in off if z[0] > 0.5]
um_p = [z for z in poff if not any(abs(z[0] - a[0]) < 1e-8 and abs(z[1] - a[1]) < 1e-8 for a in offr)]
um_a = [a for a in offr if not any(abs(z[0] - a[0]) < 1e-8 and abs(z[1] - a[1]) < 1e-8 for z in poff)]
maxdiff = max((min(abs(z[0] - a[0]) + abs(z[1] - a[1]) for a in offr) for z in poff), default=0) if offr else float('nan')
if have_pari: P(f"   pary poza prosta (Re>1/2): PARI bez pary w Arb: {len(um_p)} {um_p[:3]}; Arb bez pary w PARI: {len(um_a)} {[(a[0], a[1]) for a in um_a[:3]]}; max |roznica| dopasowanych: {maxdiff:.2e}")
P(f"   niecertyfikowane pudelka Arb: {[(a[0], a[1]) for a in off if not a[3]][:5]}")
# zera z Re s > 1 albo < 0
P(f"   zera z Re s > 1 (Arb): {len([a for a in offr if a[0] > 1])}; max Re = {max((a[0] for a in offr), default=float('nan')):.6f}")
# bloki
P(f"   bloki (wysokosc {Tf/nblok:g}): k, N_on, N_off, N_tot, N_off/N_tot, srednia (Re-1/2)logT dla Re>1/2")
tot_on = tot_off = 0
for k in range(nblok):
    a, b = k * Tf / nblok, (k + 1) * Tf / nblok
    non_k = sum(1 for z in on if a < z[0] <= b)
    offk = [z for z in offr if a < z[1] <= b]
    noff_k = 2 * len(offk)
    nt = non_k + noff_k
    mean_x = sum((z[0] - 0.5) * math.log(z[1]) for z in offk) / len(offk) if offk else float('nan')
    P(f"   {k+1:3d} {non_k:6d} {noff_k:6d} {nt:6d} {noff_k/nt if nt else float('nan'):8.4f} {mean_x:8.4f}")
    tot_on += non_k; tot_off += noff_k
P(f"   razem: N_on={tot_on}, N_off={tot_off}, N_tot={tot_on+tot_off}, odsetek={tot_off/(tot_on+tot_off):.4f}")
# rozklad x = (Re rho - 1/2) log(Im rho), Re > 1/2 (opis)
xs = sorted((z[0] - 0.5) * math.log(z[1]) for z in offr)
if xs:
    q = lambda p: xs[min(len(xs) - 1, int(p * len(xs)))]
    P(f"   x=(Re-1/2)log t, Re>1/2, n={len(xs)}: min {xs[0]:.4f}, kwartyle {q(0.25):.4f} {q(0.5):.4f} {q(0.75):.4f}, max {xs[-1]:.4f}, srednia {sum(xs)/len(xs):.4f}")
    # odleglosc od prostej bez skalowania
    ds = sorted(z[0] - 0.5 for z in offr)
    P(f"   d=Re-1/2: min {ds[0]:.3e}, mediana {ds[len(ds)//2]:.4f}, max {ds[-1]:.4f}")
if Tcut:
    c_on = sum(1 for z in on if z[0] < Tcut); c_off = 2 * sum(1 for z in offr if z[1] < Tcut)
    P(f"   Im s < {Tcut:g} (porownanie z RAPORT1 5.2a, 0 < Im s < 400): N_on={c_on}, N_off={c_off}, N_tot={c_on+c_off}, odsetek={c_off/(c_on+c_off):.4f} ({100*c_off/(c_on+c_off):.1f} %)")
# wzor B par.1: (T/pi) log(T sqrt|D| / (2 pi e))
P(f"   wiodacy czlon N(T) (B par.1): {Tf/math.pi*math.log(Tf*math.sqrt(-D)/(2*math.pi*math.e)):.2f} vs N_tot={tot_on+tot_off} (konwencja: Im s >= 0.05)")
open(f"out/porownanie_D{D}_T{T}.txt", "a", encoding="utf-8").write("\n".join(lines) + "\n")

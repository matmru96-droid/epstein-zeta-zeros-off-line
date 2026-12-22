#!/bin/bash
# Kolejka obliczen ULTRAPLAN (19.10.2026; przebudowa 20.10.2026), IDEMPOTENTNA i WZNAWIALNA: po restarcie komputera
#   nohup bash kod/kolejka.sh > out/log_kolejka.txt 2>&1 &
# (WSL, z katalogu glownego; przed startem `grep -l $'\r' kod/*.sh` musi byc puste - CRLF psuje skrypty w WSL).
# Kazdy etap pomija prace zakonczona (plik wynikowy) albo juz liczona (pgrep) i wznawia przerwana (pliki stanu);
# mozna uruchomic ponownie w kazdej chwili (etapy sprawdzaja, czy ich pakiety juz dzialaja). 12 rdzeni; cel <= 14 procesow.
# Etapy:
#   0. eksploracyjne T = 10^4 (3 formy, 10 czesci) - wznowienie, jesli nieskonczone;
#   1a. skladowe P3 zbioru potwierdzajacego - niepelne liczone od nowa (nie sa wznawialne);
#   2. M2 (T = 10^3, 5 losowan; 28.10 K6b): kolejka B = zbior decyzyjny -148 -228 -840 i A = opisowe -20 -24 -40 -52 -84 -120 rownolegle; 2b. M2' (kod/zq_cert_m2b) -148 -228 -840 po walidacji (out/m2b_zwalidowany.txt);
#   3. zbior potwierdzajacy T = 10^4 po eksploracyjnych: h = 2 i h = 4 po 2 czesci, potem -840 w 6 czesciach;
#   1b. test rownowaznosci formy niewymiernej (r5.0 vs -20, T = 30); po ZGODNE i po skladowych: pilot P5 sqrt(2), T = 400, 4 czesci;
#   1c. po pilocie (gdy certyfikat zamkniety) pozostale formy P5: sqrt3, cbrt2, phi, e, pi, T = 400, po 4 czesci, jedna naraz (decyzja 20.10).
#   1d. (v4, 20.10 IV, decyzja D9) formy P8 przy T = 400 po pilocie P5 (lub gdy pilot nie dziala): (1,1,6), (1,1,8), (1,1,15), -56 = (1,0,14),
#       binarka kod/zq_cert_abc, po 4 czesci, jedna naraz; po kazdej formie weryfikacja PARI reczna (kod/z3_pari_weryfikacja_abc.gp).
#   4.  (v5, 20.10 V, decyzja D10/P9) NOWA PROBKA P9 przy T = 10^3, metoda rodzajowa (kod/zq_cert_abc), trzy lancuchy rownolegle:
#       h = 2: -35 -51 -91 -115 -123 (K = 2); h = 4: -132 -168 -195 -280 (K = 2); h = 8/16: -420 -660 (K = 2), potem -5460 (K = 4);
#       etap 1c (pozostale formy P5) czeka na koniec P9; etap 3 bez -840 (D1: -840 przy T = 10^4 wycofane).
cd "$(dirname "$0")/.." || exit 1
log() { echo "$(date '+%m-%d %H:%M') $*"; }
gotowe() { [ -s "out/zq_cert_D$1_T$2_zeros.csv" ]; }
dziala() { pgrep -f "$1" > /dev/null; }
nproc_zq() { pgrep -c -f "^kod/zq_cert" ; }
czekaj_rdzenie() { while [ "$(nproc_zq)" -gt "$1" ]; do sleep 300; done; }
m2_gotowe() { local D s; for D in "$@"; do for ((s=1; s<=5; s++)); do [ -s "out/zq_cert_D${D}_T1000_sur${s}_zeros.csv" ] || return 1; done; done; return 0; }
M2="uruchom_m2.sh kod/zq_cert_m2 1000 5"
m2b_gotowe() { local D s; for D in "$@"; do for ((s=1; s<=5; s++)); do [ -s "out/zq_cert_D${D}_T1000_sur2_${s}_zeros.csv" ] || return 1; done; done; return 0; }
M2B="uruchom_m2b.sh kod/zq_cert_m2b 1000 5"

# dozorca obciazenia (v5b, 20.10 V): limit dzialajacych procesow z out/limit_procesow.txt (domyslnie 3 = 25%; 12 = pelna moc)
rm -f out/limit_tymczasowy.txt
dziala "^bash kod/dozor.sh" || { nohup bash kod/dozor.sh >> out/log_dozor.txt 2>&1 & }

# etap 0: eksploracyjne T = 10^4
if ! gotowe -20 10000 || ! gotowe -24 10000; then
  if dziala "uruchom_zq_czesci.sh 10000 3 -20"; then log "etap 0: -20 -24 juz dziala"; else log "etap 0: wznawiam -20 -24 (T=10^4)"; bash kod/uruchom_zq_czesci.sh 10000 3 -20 -24 > out/log_pakiet_czesci_h2_T10000.txt 2>&1 & fi
fi
if ! gotowe -84 10000; then
  if dziala "uruchom_zq_czesci.sh 10000 4 -84"; then log "etap 0: -84 juz dziala"; else log "etap 0: wznawiam -84 (T=10^4)"; bash kod/uruchom_zq_czesci.sh 10000 4 -84 > out/log_pakiet_czesci_84_T10000.txt 2>&1 & fi
fi
sleep 5

# etap 1a: skladowe P3 (plik niepelny = < 90002 wierszy -> od nowa)
if ! dziala "^kod/zq_skladowe"; then
  for D in -40 -52 -148 -120 -228 -840; do
    F="out/zq_skladowe_D${D}_100_1000.txt"
    if [ ! -s "$F" ] || [ "$(wc -l < "$F")" -lt 90002 ]; then
      log "etap 1a: skladowe $D (od nowa)"; kod/zq_skladowe "$D" 100 1000 0.01 > "$F" 2> "out/log_skladowe_D${D}.txt"
      log "etap 1a: skladowe $D gotowe; P3: python kod/p3_przeciecia.py $D 1000 100 1000 (Windows)"
    fi
  done &
fi

# etap 2: M2 (28.10 K6b) - kolejka B = zbior decyzyjny reguly (7): -148 -228 -840 (priorytet dozorcy 2), kolejka A = opisowe -20 -24 -40 -52 -84 -120 (priorytet 4, po P9 h = 2); rownolegle; kazda najwyzej raz
(
  m2_gotowe -20 -24 -40 -52 -84 -120 || dziala "$M2 -20 " || { log "etap 2: M2 kolejka A (-20 -24 -40 -52 -84 -120; opisowe)"; bash kod/uruchom_m2.sh kod/zq_cert_m2 1000 5 -20 -24 -40 -52 -84 -120 > out/log_pakiet_m2_A.txt 2>&1 & }
  m2_gotowe -148 -228 -840 || dziala "$M2 -148 " || { log "etap 2: M2 kolejka B (-148 -228 -840; zbior decyzyjny (7))"; bash kod/uruchom_m2.sh kod/zq_cert_m2 1000 5 -148 -228 -840 > out/log_pakiet_m2_B.txt 2>&1 & }
  sleep 10
  while dziala "$M2 -20 " || dziala "$M2 -148 "; do sleep 300; done
  log "etap 2: koniec (M2: python kod/m2_porownaj.py D 1000 5 dla kazdej formy, Windows)"
) &

# etap 2b: M2' - surogat zachowujacy szkielet (K6b, B par.5 (f)): kod/zq_cert_m2b (ZQ_SUR2=ziarno 1..5), zbior decyzyjny; start dopiero po walidacji (niepusty out/m2b_zwalidowany.txt)
(
  m2b_gotowe -148 -228 -840 || dziala "$M2B -148 " || {
    while [ ! -s out/m2b_zwalidowany.txt ] || [ ! -x kod/zq_cert_m2b ]; do sleep 600; done
    log "etap 2b: M2' kolejka (-148 -228 -840; kod/zq_cert_m2b)"; bash kod/uruchom_m2b.sh kod/zq_cert_m2b 1000 5 -148 -228 -840 > out/log_pakiet_m2b.txt 2>&1 & }
  sleep 10
  while dziala "$M2B -148 "; do sleep 300; done
  log "etap 2b: koniec (M2': python kod/m2_porownaj.py D 1000 5 sufiks=sur2, Windows)"
) &

# etap 3: zbior potwierdzajacy T = 10^4 po eksploracyjnych
(
  while ! gotowe -20 10000 || ! gotowe -24 10000 || ! gotowe -84 10000; do sleep 600; done
  czekaj_rdzenie 4
  if gotowe -40 10000 && gotowe -52 10000 && gotowe -148 10000 && gotowe -120 10000 && gotowe -228 10000; then :
  elif dziala "uruchom_zq_czesci.sh 10000 2 -40"; then :
  else log "etap 3: zbior potwierdzajacy T=10^4, h=2 i h=4 po 2 czesci"; bash kod/uruchom_zq_czesci.sh 10000 2 -40 -52 -148 -120 -228 > out/log_pakiet_potw_T10000.txt 2>&1; fi
  while dziala "uruchom_zq_czesci.sh 10000 2 -40"; do sleep 600; done
  log "etap 3: koniec (-840 przy T=10^4 wycofane, D1 20.10 V)"
) &

# etap 1b: test rownowaznosci formy niewymiernej (lam2 = 5 jako r5.0 vs D = -20, T = 30) - warunek pilota P5
L2=r1.4142135623730951
if ! gotowe $L2 400 && ! dziala "uruchom_zq_czesci.sh 400 4 r1.41"; then
  if [ ! -s out/test_irr_T30.txt ] || ! grep -q "^ZGODNE" out/test_irr_T30.txt; then
    log "etap 1b: test r5.0 vs -20 (T=30)"
    mkdir -p out/test_irr/out; rm -f out/test_irr/out/*
    ( cd out/test_irr && ../../kod/zq_cert_irr r5.0 30 64 0.05 - pelny > log_r5.txt 2>&1; ../../kod/zq_cert_irr -20 30 64 0.05 - pelny > log_m20.txt 2>&1 )
    python3 - > out/test_irr_T30.txt 2>&1 <<'EOF'
import csv
def rd(fn):
    on=[]; off=[]
    for r in list(csv.reader(open(fn)))[1:]:
        (on if r[0]=="on" else off).append((round(float(r[1]),9), round(float(r[2]),9)))
    return sorted(on), sorted(off)
A=rd("out/test_irr/out/zq_cert_Dr5.0_T30_zeros.csv"); B=rd("out/test_irr/out/zq_cert_D-20_T30_zeros.csv")
ok = len(A[0])==len(B[0]) and len(A[1])==len(B[1])
don = max([abs(x[1]-y[1]) for x,y in zip(A[0],B[0])]+[0]); doff = max([max(abs(x[0]-y[0]),abs(x[1]-y[1])) for x,y in zip(A[1],B[1])]+[0])
print("on", len(A[0]), len(B[0]), "off", len(A[1]), len(B[1]), "max roznice", don, doff)
print("ZGODNE" if ok and don < 1e-7 and doff < 1e-7 else "NIEZGODNE")
EOF
    log "etap 1b: $(tail -1 out/test_irr_T30.txt)"
  fi
  if grep -q "^ZGODNE" out/test_irr_T30.txt; then
    ( while dziala "^kod/zq_skladowe"; do sleep 120; done
      log "etap 1: pilot P5 lam2=sqrt(2) T=400 (4 czesci)"
      ZQ_BIN=kod/zq_cert_irr bash kod/uruchom_zq_czesci.sh 400 4 $L2 > out/log_pakiet_p5_T400.txt 2>&1
      log "etap 1: pilot P5 koniec: $(grep '^# WYNIK' out/zq_cert_D${L2}_T400.txt 2>/dev/null | cut -c1-160)" ) &
  else
    log "etap 1: pilot P5 NIE uruchomiony (test niezgodny)"
  fi
fi
# etap 1c (20.10, decyzja D1/P5): pozostale formy P5 przy T = 400 po pilocie, po 4 czesci, jedna naraz - tylko gdy pilot zamknal certyfikat
p9_gotowe() { local D; for D in -35 -51 -91 -115 -123 -132 -168 -195 -280 -420 -660 -5460; do gotowe $D 1000 || return 1; done; return 0; }
(
  while ! gotowe $L2 400; do sleep 600; done
  while ! p9_gotowe; do sleep 600; done   # v5: pozostale formy P5 dopiero po probce P9 (priorytety D10)
  if grep -q "CERTYFIKAT ZAMKNIETY" "out/zq_cert_D${L2}_T400.txt" 2>/dev/null; then
    for F in r1.7320508075688772 r1.2599210498948732 r1.618033988749895 r2.718281828459045 r3.141592653589793; do   # sqrt3, cbrt2, phi, e, pi
      gotowe $F 400 && continue
      if dziala "uruchom_zq_czesci.sh 400 4 $F"; then while dziala "uruchom_zq_czesci.sh 400 4 $F"; do sleep 600; done; continue; fi
      log "etap 1c: P5 forma $F T=400 (4 czesci)"
      ZQ_BIN=kod/zq_cert_irr bash kod/uruchom_zq_czesci.sh 400 4 $F > "out/log_pakiet_p5_${F}_T400.txt" 2>&1
      log "etap 1c: $F koniec: $(grep '^# WYNIK' out/zq_cert_D${F}_T400.txt 2>/dev/null | cut -c1-160)"
    done
  else
    log "etap 1c: pilot bez zamknietego certyfikatu - pozostale formy P5 NIE uruchomione"
  fi
  log "etap 1c: koniec (porownac z RAPORT1 5.2a; odsetek (ii) dla sqrt3 i cbrt2)"
) &
# etap 1d (v4, 20.10 IV, decyzja D9 - B par.3 P8 KOREKTA ZAKRESU): formy P8 przy T = 400 po pilocie P5, po 4 czesci, jedna naraz
(
  while dziala "uruchom_zq_czesci.sh 400 4 r1.41"; do sleep 600; done
  for F in q1_1_6 q1_1_8 q1_1_15 q1_0_14; do   # D = -23, -31, -59, -56
    gotowe $F 400 && continue
    if dziala "uruchom_zq_czesci.sh 400 4 $F"; then while dziala "uruchom_zq_czesci.sh 400 4 $F"; do sleep 600; done; continue; fi
    log "etap 1d: P8 forma $F T=400 (4 czesci, kod/zq_cert_abc)"
    ZQ_BIN=kod/zq_cert_abc bash kod/uruchom_zq_czesci.sh 400 4 $F > "out/log_pakiet_p8_${F}_T400.txt" 2>&1
    log "etap 1d: $F koniec: $(grep '^# WYNIK' out/zq_cert_D${F}_T400.txt 2>/dev/null | cut -c1-160)"
  done
  log "etap 1d: koniec (weryfikacja PARI: echo 'qa=1; qb=1; qc=6; T=400; read(\"kod/z3_pari_weryfikacja_abc.gp\")' | gp -q, analogicznie (1,1,8), (1,1,15), (1,0,14))"
) &
# etap 4 (v5, 20.10 V, decyzja D10 - B par.3 P9, rejestracja PRZED obliczeniem): nowa probka P9 przy T = 10^3, trzy lancuchy
p9_lancuch() {   # p9_lancuch NAZWA K D1 D2 ...
  local N=$1 K=$2 F; shift 2
  for F in "$@"; do
    gotowe $F 1000 && continue
    if dziala "uruchom_zq_czesci.sh 1000 $K $F"; then while dziala "uruchom_zq_czesci.sh 1000 $K $F"; do sleep 600; done; continue; fi
    log "etap 4 ($N): P9 forma $F T=1000 ($K czesci, kod/zq_cert_abc)"
    ZQ_BIN=kod/zq_cert_abc bash kod/uruchom_zq_czesci.sh 1000 $K $F > "out/log_pakiet_p9_${F}_T1000.txt" 2>&1
    log "etap 4 ($N): $F koniec: $(grep '^# WYNIK' out/zq_cert_D${F}_T1000.txt 2>/dev/null | cut -c1-160)"
  done
}
( p9_lancuch h2 2 -35 -51 -91 -115 -123; log "etap 4 (h2): koniec" ) &
( p9_lancuch h4 2 -132 -168 -195 -280; log "etap 4 (h4): koniec" ) &
( p9_lancuch h8 2 -420 -660; p9_lancuch h16 4 -5460; log "etap 4 (h8/h16): koniec (z2_test_u m1=out/m1_rm_P9.json, PARI)" ) &
wait
log "kolejka: wszystkie etapy zakonczone"

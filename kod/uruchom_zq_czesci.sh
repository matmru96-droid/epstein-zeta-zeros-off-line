#!/bin/bash
# Przebieg kod/zq_cert w K czesciach na forme, WZNAWIALNY po wylaczeniu komputera (18.10.2026).
# Uzycie (WSL, z katalogu glownego): bash kod/uruchom_zq_czesci.sh T K D1 D2 ...
# Dla kazdej formy (formy rownolegle, etapy po kolei):
#   1. brak stanu glownego out/zq_stan_D<D>_T<T>.bin  -> K procesow "skan K k" (pasma t; pomija
#      pasma z gotowym plikiem czesci), potem "zlacz K" (scalenie w stan glowny etapu 2);
#   2. K procesow "cert K k" (certyfikacja pudelek i = k mod K; postep w out/zq_stan_..._cz<k>.bin,
#      zapis co ZQ_ZAPIS_S s, domyslnie 600; po przerwaniu ten sam skrypt wznawia od zapisu);
#   3. "scal K": scalenie czesci, winding (kroki 2-5), krok 8, zapis CSV i WYNIK w dzienniku.
# Po restarcie komputera uruchomic ponownie to samo polecenie. Logi: out/log_czesci_D<D>_T<T>.txt.
T=$1; K=$2; shift 2
ZQ=${ZQ_BIN:-kod/zq_cert}   # binarka (np. ZQ_BIN=kod/zq_cert_irr dla form niewymiernych r<lam2>)
for D in "$@"; do
  (
    S="out/zq_stan_D${D}_T${T}.bin"
    if [ ! -f "$S" ]; then
      for ((k=0; k<K; k++)); do
        [ -f "out/zq_stan_D${D}_T${T}_skan${k}.bin" ] && continue
        "$ZQ" "$D" "$T" 64 0.05 - skan "$K" "$k" > "out/log_skan_D${D}_T${T}_${k}.txt" 2>&1 &
      done
      wait
      "$ZQ" "$D" "$T" 64 0.05 - zlacz "$K" > "out/log_zlacz_D${D}_T${T}.txt" 2>&1
    fi
    for ((k=0; k<K; k++)); do
      "$ZQ" "$D" "$T" 64 0.05 - cert "$K" "$k" > "out/log_cert_D${D}_T${T}_${k}.txt" 2>&1 &
    done
    wait
    "$ZQ" "$D" "$T" 64 0.05 - scal "$K" > "out/log_scal_D${D}_T${T}.txt" 2>&1
    grep '^# WYNIK\|^# ewaluacji\|NIEROZ\|NIEJEDNO' "out/zq_cert_D${D}_T${T}.txt" | tail -n 4 | cut -c1-200
  ) > "out/log_czesci_D${D}_T${T}.txt" 2>&1 &
done
wait
for D in "$@"; do echo "== D=$D"; cat "out/log_czesci_D${D}_T${T}.txt"; done

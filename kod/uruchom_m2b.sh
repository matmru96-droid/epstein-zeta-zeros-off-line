#!/bin/bash
# M2' (B par.5 (f), K6b 28.10.2026): surogat zachowujacy szkielet Z_sur'(s) = T(s) + T(1-s) + exp(pi tau/2) B(s + i tau)
# dla form D1 D2 ... z ziarnami 1..S, T = 10^3, WZNAWIALNY. Uzycie (WSL, z katalogu glownego):
#   bash kod/uruchom_m2b.sh BIN T S D1 D2 ...     BIN = kod/zq_cert_m2b (tryb ZQ_SUR2=<ziarno>), T = granica, S = liczba losowan.
# Formy liczone PO KOLEI (jeden proces), losowania po kolei; gotowe (jest ..._zeros.csv) pomijane,
# przerwane (jest plik stanu) wznawiane trybem wznow. Po restarcie komputera: to samo polecenie (kolejka etap 2b robi to sama).
# Dziennik przebiegu: out/zq_cert_D<D>_T<T>_sur2_<s>.txt; wynik: ..._zeros.csv; stan: out/zq_stan_D<D>_T<T>_sur2_<s>.bin; log pakietu: stdout.
# Odbior (Windows): python kod/m2_porownaj.py D T S sufiks=sur2 (przerywa, gdy dziennik ma wiersz TEST/CENTR=0/bez odbicia albo niezgodne kresy > 0)
BIN=$1; T=$2; S=$3; shift 3
unset ZQ_SUR2_TAU ZQ_SUR2_CENTR ZQ_SUR2_REFL ZQ_SUR   # (recenzja K6b 28.10) zmienne testowe/trybu sur nie moga dzialac w produkcji M2'
for D in "$@"; do
  for ((s=1; s<=S; s++)); do
    CSV="out/zq_cert_D${D}_T${T}_sur2_${s}_zeros.csv"
    STAN="out/zq_stan_D${D}_T${T}_sur2_${s}.bin"
    if [ -s "$CSV" ]; then echo "D=$D s=$s: gotowe"; continue; fi
    if [ -s "$STAN" ]; then M=wznow; else M=pelny; fi
    echo "D=$D s=$s: start ($M) $(date +%H:%M:%S)"
    ZQ_SUR2=$s "$BIN" "$D" "$T" 64 0.05 - "$M" > "out/log_m2b_D${D}_T${T}_s${s}.txt" 2>&1
    grep '^# WYNIK\|NIEROZ\|NIEJEDNO\|Re s > 1' "out/zq_cert_D${D}_T${T}_sur2_${s}.txt" | tail -n 3 | cut -c1-200
  done
done

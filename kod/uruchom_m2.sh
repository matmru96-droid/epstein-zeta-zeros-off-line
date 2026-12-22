#!/bin/bash
# M2 (B par.5, protokol 15.10.2026): model surogatowy Z_sur dla form D1 D2 ... z ziarnami 1..S, T = 10^3,
# WZNAWIALNY (19.10.2026). Uzycie (WSL, z katalogu glownego): bash kod/uruchom_m2.sh BIN T S D1 D2 ...
#   BIN = binarka (kod/zq_cert_m2 dopoki stare przebiegi uzywaja kod/zq_cert), T = granica, S = liczba losowan.
# Formy liczone PO KOLEI (jeden proces), losowania po kolei; gotowe (jest ..._zeros.csv) pomijane,
# przerwane (jest plik stanu) wznawiane trybem wznow. Po restarcie komputera: to samo polecenie.
# Dziennik przebiegu: out/zq_cert_D<D>_T<T>_sur<s>.txt; wynik: ..._zeros.csv; log pakietu: stdout.
BIN=$1; T=$2; S=$3; shift 3
for D in "$@"; do
  for ((s=1; s<=S; s++)); do
    CSV="out/zq_cert_D${D}_T${T}_sur${s}_zeros.csv"
    STAN="out/zq_stan_D${D}_T${T}_sur${s}.bin"
    if [ -s "$CSV" ]; then echo "D=$D s=$s: gotowe"; continue; fi
    if [ -s "$STAN" ]; then M=wznow; else M=pelny; fi
    echo "D=$D s=$s: start ($M) $(date +%H:%M:%S)"
    ZQ_SUR=$s "$BIN" "$D" "$T" 64 0.05 - "$M" > "out/log_m2_D${D}_T${T}_s${s}.txt" 2>&1
    grep '^# WYNIK\|NIEROZ\|NIEJEDNO\|Re s > 1' "out/zq_cert_D${D}_T${T}_sur${s}.txt" | tail -n 3 | cut -c1-200
  done
done

#!/bin/bash
# M2 (jak kod/uruchom_m2.sh), ale dla JAWNEJ listy par D:ziarno - rozlaczne listy w kilku pasach nie licza tego samego
# ziarna dwa razy (08.12.2026, B par.9 (s)). Uzycie (z katalogu glownego): bash kod/uruchom_m2_lista.sh BIN T [czekaj=WZORZEC] D:s ...
#   czekaj=WZORZEC - start dopiero, gdy zaden proces nie ma linii polecen ZACZYNAJACEJ SIE od WZORZEC
#   (pgrep -f "^WZORZEC"; zakotwiczenie, bo linia polecen tego skryptu tez zawiera WZORZEC), np. czekaj="kod/zq_cert_m2 -148 ".
# Gotowe (jest ..._zeros.csv) pomijane, przerwane (jest plik stanu) wznawiane trybem wznow; limit procesow pilnuje kod/dozor.sh.
BIN=$1; T=$2; shift 2
case "$1" in czekaj=*) W=${1#czekaj=}; shift; while pgrep -f -- "^$W" > /dev/null; do sleep 600; done;; esac
for it in "$@"; do
  D=${it%%:*}; s=${it##*:}
  CSV="out/zq_cert_D${D}_T${T}_sur${s}_zeros.csv"; STAN="out/zq_stan_D${D}_T${T}_sur${s}.bin"
  if [ -s "$CSV" ]; then echo "D=$D s=$s: gotowe"; continue; fi
  if [ -s "$STAN" ]; then M=wznow; else M=pelny; fi
  echo "D=$D s=$s: start ($M) $(date +%m-%d_%H:%M:%S)"
  ZQ_SUR=$s "$BIN" "$D" "$T" 64 0.05 - "$M" > "out/log_m2_D${D}_T${T}_s${s}.txt" 2>&1
  grep '^# WYNIK\|NIEROZ\|NIEJEDNO' "out/zq_cert_D${D}_T${T}_sur${s}.txt" | tail -n 2 | cut -c1-200
done

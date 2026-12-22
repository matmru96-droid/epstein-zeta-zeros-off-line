#!/bin/bash
# Pakiet przebiegow implementacji 2 (Arb, kod/zq_cert.c) z kandydatami z PARI.
# Uzycie (WSL, z katalogu glownego): bash kod/uruchom_zq_cert.sh T h D1 D2 ...
# Kazda forma w osobnym procesie (rownolegle); log w out/log_cert_D<D>_T<T>.txt.
T=$1; H=$2; shift 2
for D in "$@"; do
  C="out/z3_pari_D${D}_T${T}_off.txt"; [ -f "$C" ] || C=""
  kod/zq_cert "$D" "$T" 64 "$H" $C > "out/log_cert_D${D}_T${T}.txt" 2>&1 &
done
wait
for D in "$@"; do grep '^# WYNIK\|^# ewaluacji\|NIEROZ\|NIEJEDNO' "out/log_cert_D${D}_T${T}.txt" | cut -c1-200; done

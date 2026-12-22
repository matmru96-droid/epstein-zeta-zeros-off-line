#!/bin/bash
# Pakiet weryfikacji PARI (kod/z3_pari_weryfikacja.gp) list zer Arb dla form m^2 + lam2 n^2.
# Uzycie (WSL, z katalogu glownego): bash kod/uruchom_wer_pari.sh T lam2_1 lam2_2 ...
T=$1; shift
for L in "$@"; do
  echo "lam2=$L; T=$T; read(\"kod/z3_pari_weryfikacja.gp\")" | gp -q > "out/log_wer_lam${L}_T${T}.txt" 2>&1 &
done
wait
for L in "$@"; do tail -n 1 "out/log_wer_lam${L}_T${T}.txt" | cut -c1-260; done

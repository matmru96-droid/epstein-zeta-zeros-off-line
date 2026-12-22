#!/bin/bash
# Pakiet przebiegow implementacji 1 (PARI, kod/z3_pari.gp) dla form m^2 + lam2 n^2.
# Uzycie (WSL, z katalogu glownego projektu): bash kod/uruchom_z3_pari.sh T lam2_1 lam2_2 ...
# Kazda forma w osobnym procesie gp (rownolegle), log w out/log_pari_D<D>_T<T>.txt.
T=$1; shift
for L in "$@"; do
  D=$((-4*L))
  echo "Mq=Mat([1,0;0,$L]); cen=1/2; sR=2; T=$T; tag=\"D$D\"; read(\"kod/z3_pari.gp\")" | gp -q > "out/log_pari_D${D}_T${T}.txt" 2>&1 &
done
wait
for L in "$@"; do D=$((-4*L)); tail -n 1 "out/log_pari_D${D}_T${T}.txt" | cut -c1-250; done

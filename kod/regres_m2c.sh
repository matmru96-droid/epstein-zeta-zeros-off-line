#!/bin/bash
# regresja zq_cert_m2c wobec odniesien out/test_k6b (K6b, 28.10.2026)
R="/mnt/e/repo/Zera dzet Epsteina"; B="$R/kod/zq_cert_m2c"; mkdir -p "$R/tmp/m2c" && cd "$R/tmp/m2c" || exit 1
run() { d=$1; shift; rm -rf $d; mkdir -p $d/out; ( cd $d && env "$@" > log.txt 2>&1 ) & }
run a_sur ZQ_SUR=1 "$B" -20 100 64 0.05 - pelny
run a_norm X=1 "$B" -20 100 64 0.05 - pelny
run c_sur2 ZQ_SUR2=1 "$B" -20 100 64 0.05 - pelny
run i_irr X=1 "$B" r5.0 10 64 0.05 - pelny
run i_abc X=1 "$B" q1_1_6 10 64 0.05 - pelny
wait
for p in "a_sur a_sur_m2b_final zq_cert_D-20_T100_sur1_zeros.csv" "a_norm a_norm_m2b_final zq_cert_D-20_T100_zeros.csv" "c_sur2 c_sur2_final zq_cert_D-20_T100_sur2_1_zeros.csv" "i_irr i_irr_m2b zq_cert_Dr5_T10_zeros.csv" "i_abc i_abc_m2b zq_cert_Dq1_1_6_T10_zeros.csv"; do
  set -- $p; f=$(ls $1/out/*_zeros.csv | head -1); g=$(ls "$R/out/test_k6b/$2/out/"*_zeros.csv | head -1)
  cmp -s "$f" "$g" && echo "$1: CSV IDENTYCZNY ($(basename $f))" || echo "$1: CSV ROZNY ($f vs $g)"
  grep -h "# WYNIK" $1/out/*.txt | cut -c1-150
done

#!/bin/bash
# odbior_p9.sh - odbior jednej formy P9 (ULTRAPLAN 11.4 K3/K4/K7; 24.10.2026 K3):
#   1. czeka, az dziennik out/zq_cert_D<D>_T<T>.txt ma wiersz "# WYNIK ... CERTYFIKAT ZAMKNIETY"
#      (regula odbioru ULTRAPLAN 11.2: sam plik _zeros.csv nie wystarcza);
#   2. uruchamia niezalezna weryfikacje PARI (kod/z3_pari_weryfikacja_abc.gp) z FORMA GLOWNA (qa,qb,qc)
#      rodzaju glownego i Dstr="<D>" (lista zer z metody rodzajowej, out/zq_cert_D<D>_T<T>_zeros.csv);
#      wynik out/z3_pari_wer_D<D>_T<T>.txt, log out/log_wer_D<D>_T<T>.txt;
#   3. na czas PARI (~20 min, niewznawialne) obniza limit dozorcy o 1 przez out/limit_tymczasowy.txt,
#      zeby PARI + procesy Arb nie przekroczyly 25 % CPU (polecenie Mateusza 20.10); po PARI kasuje plik.
#   Idempotentny: gdy out/z3_pari_wer_D<D>_T<T>.txt juz istnieje, PARI nie jest powtarzane.
#   Test U/P9 (python kod/z2_test_u.py D T m1=out/m1_rm_P9.json) uruchamia agent w Windows (numpy).
# Uzycie (WSL, z katalogu glownego): nohup bash kod/odbior_p9.sh D qa qb qc [T=1000] >> out/log_odbior_p9.txt 2>&1 &
#   np. bash kod/odbior_p9.sh -35 1 1 9      (formy glowne: ULTRAPLAN 11.4 K3)
# Wylaczenie komputera: strata najwyzej biezacego PARI (~20 min); po restarcie uruchomic ponownie.
D=$1; QA=$2; QB=$3; QC=$4; T=${5:-1000}
DZ="out/zq_cert_D${D}_T${T}.txt"
WER="out/z3_pari_wer_D${D}_T${T}.txt"
LOGW="out/log_wer_D${D}_T${T}.txt"
log() { echo "$(date '+%m-%d %H:%M') odbior_p9 D=$D: $*"; }
[ -z "$QC" ] && { echo "uzycie: bash kod/odbior_p9.sh D qa qb qc [T]"; exit 1; }
DD=$((QB*QB - 4*QA*QC))
[ "$DD" != "$D" ] && { log "BLAD: forma ($QA,$QB,$QC) ma D=$DD, nie $D"; exit 1; }
log "start (forma glowna ($QA,$QB,$QC), T=$T); czekam na CERTYFIKAT ZAMKNIETY w $DZ"
while ! { [ -f "$DZ" ] && grep -q "CERTYFIKAT ZAMKNIETY" "$DZ"; }; do
  if [ -f "$DZ" ] && grep -q "BEZ CERTYFIKATU\|NIEJEDNOZNACZNY" "$DZ"; then
    log "UWAGA: dziennik ma BEZ CERTYFIKATU / NIEJEDNOZNACZNY - odbior wstrzymany (sprawdz $DZ)"; exit 2
  fi
  sleep 120
done
log "certyfikat zamkniety: $(grep 'CERTYFIKAT ZAMKNIETY' "$DZ" | tail -1 | cut -c1-200)"
[ -f "out/zq_cert_D${D}_T${T}_zeros.csv" ] || { log "BLAD: brak out/zq_cert_D${D}_T${T}_zeros.csv"; exit 3; }
if [ -f "$WER" ] && grep -q "^ZGODNOSC" "$WER"; then
  log "PARI juz wykonane: $(grep '^ZGODNOSC' "$WER" | cut -c1-120)"
else
  L=3; [ -f out/limit_procesow.txt ] && L=$(tr -dc 0-9 < out/limit_procesow.txt); [ -z "$L" ] && L=3
  LT=$((L > 1 ? L - 1 : 1))
  echo "$LT" > out/limit_tymczasowy.txt
  log "PARI start (limit tymczasowy dozorcy $LT na czas PARI)"
  echo "qa=$QA; qb=$QB; qc=$QC; T=$T; Dstr=\"$D\"; read(\"kod/z3_pari_weryfikacja_abc.gp\")" | gp -q > "$LOGW" 2>&1
  rm -f out/limit_tymczasowy.txt
  if [ -f "$WER" ]; then log "PARI koniec: $(grep '^ZGODNOSC' "$WER" | cut -c1-120)"; else log "BLAD PARI: brak $WER (zob. $LOGW)"; exit 4; fi
fi
log "koniec; dalej w Windows: python kod/z2_test_u.py $D $T m1=out/m1_rm_P9.json"

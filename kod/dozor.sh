#!/bin/bash
# Dozorca obciazenia (20.10.2026 V; polecenie Mateusza: "max 25% CPU, wykonuje inna prace"). Utrzymuje najwyzej LIMIT
# dzialajacych procesow liczacych kod/zq_* (reszta zatrzymana SIGSTOP, wznawiana SIGCONT wg priorytetu, bez utraty danych);
# LIMIT czyta co 30 s z out/limit_procesow.txt (brak pliku = 3, czyli 25% z 12 rdzeni; 12 = pelna moc).
# Start: kolejka (kod/kolejka.sh) albo recznie (WSL, z katalogu glownego; idempotentny - drugi egzemplarz konczy sie):
#   nohup bash kod/dozor.sh >> out/log_dozor.txt 2>&1 &
# Zmiana limitu w locie:  echo 12 > out/limit_procesow.txt   (pelna moc)   /   echo 3 > out/limit_procesow.txt   (25%)
# Limit tymczasowy do restartu (np. przed wylaczeniem komputera): echo 12 > out/limit_tymczasowy.txt (kolejka usuwa go przy starcie).
# Priorytet (najpierw dostaja CPU; 28.10 K6b): 1 zq_skladowe (niewznawialne) oraz etapy koncowe zlacz/scal (23.10), 2 M2 na zbiorze decyzyjnym (-148 -228 -840) i M2' (zq_cert_m2b), 3 P9 h = 2 (zq_cert_abc <D> 1000,
#   D = -35 -51 -91 -115 -123), 4 M2 opisowe (zq_cert_m2 pozostale formy), 5 P9 h = 4 (-132 -168 -195 -280), 6 P9 h = 8/16 (-420 -660 -5460) [24.10 K3: kolejnosc czeklisty 11.4],
#   7 P5 (zq_cert_irr), 8 P8 (zq_cert_abc q<a>_<b>_<c>), 9 czesci T=10^4 (zq_cert <D> 10000), 10 binarka testowa zq_cert_m2v2, 11 reszta. Procesy testowe uruchamiane z innego katalogu (../../kod/zq_..., ./kod/zq_...)
#   nie sa zatrzymywane, ale zajmuja miejsca w limicie (limit efektywny = LIMIT - ich liczba, co najmniej 1).
cd "$(dirname "$0")/.." || exit 1
if [ "$(pgrep -fc '^bash kod/dozor.sh')" -gt 1 ]; then echo "$(date '+%m-%d %H:%M') dozor: juz dziala"; exit 0; fi
prio() {
  case "$1" in
    *" zlacz "*|*" scal "*) echo 1;;   # (23.10 K1) etapy koncowe zlacz i scal najpierw: koncza forme i zwalniaja miejsce; wczesniej scal -35 stal za czescia -132 (ten sam priorytet, nizszy PID)
    "kod/zq_skladowe "*) echo 1;;
    "kod/zq_cert_m2 -148 "*|"kod/zq_cert_m2 -228 "*|"kod/zq_cert_m2 -840 "*|"kod/zq_cert_m2b "*) echo 2;;   # (28.10 K6b) M2 i M2' na zbiorze decyzyjnym reguly (7) - przed P9 h = 2
    "kod/zq_cert_m2 "*) echo 4;;   # M2 opisowe (-20 -24 -40 -52 -84 -120) po P9 h = 2 (28.10 K6b; wczesniej 2)
    "kod/zq_cert_abc -"*" 1000 "*) d=${1#kod/zq_cert_abc -}; d=${d%% *}; case "$d" in 35|51|91|115|123) echo 3;; 132|168|195|280) echo 5;; *) echo 6;; esac;;   # (24.10 K3) P9 w kolejnosci czeklisty ULTRAPLAN 11.4: h = 2 (K3) przed h = 4 (K4) przed h = 8/16 (K4/K7); przy limicie 3 trzy lancuchy nie ida rownolegle, a kolejnosc po PID dawala pierwszenstwo -132/-420 przed -51
    "kod/zq_cert_irr "*) echo 7;;
    "kod/zq_cert_abc q"*) echo 8;;
    "kod/zq_cert -"*" 10000 "*) echo 9;;
    "kod/zq_cert_m2v2 "*) echo 10;;
    *) echo 11;;
  esac
}
echo "$(date '+%m-%d %H:%M') dozor: start (limit z out/limit_procesow.txt, domyslnie 3)"
last=""
while true; do
  L=$(tr -dc '0-9' < out/limit_procesow.txt 2>/dev/null); [ -z "$L" ] && L=3
  LT=""; [ -f out/limit_tymczasowy.txt ] && LT=$(tr -dc 0-9 < out/limit_tymczasowy.txt); [ -n "$LT" ] && L=$LT   # limit tymczasowy (kolejka usuwa go przy starcie po restarcie)
  extra=$(pgrep -fc '^(\.\./)+kod/zq_|^\./kod/zq_'); L0=$L; L=$((L - extra)); [ "$L" -lt 1 ] && L=1
  lista=""
  for p in $(pgrep -f '^kod/zq_(cert|skladowe)'); do
    cmd=$(tr '\0' ' ' < "/proc/$p/cmdline" 2>/dev/null) || continue
    st=$(awk '{print $3}' "/proc/$p/stat" 2>/dev/null)
    [ -z "$st" ] && continue
    lista+="$(prio "$cmd") $p $st"$'\n'
  done
  i=0; zm=""
  while read -r pr p st; do
    [ -z "$p" ] && continue
    i=$((i+1))
    if [ "$i" -le "$L" ]; then
      [ "$st" = "T" ] && kill -CONT "$p" 2>/dev/null && zm+=" +$p"
    else
      [ "$st" != "T" ] && kill -STOP "$p" 2>/dev/null && zm+=" -$p"
    fi
  done <<< "$(printf '%s' "$lista" | sort -n -k1,1 -k2,2)"
  stan="limit $L0 (testy spoza dozoru: $extra), procesow liczacych $i (dziala $(( i < L ? i : L )))"
  if [ -n "$zm" ] || [ "$stan" != "$last" ]; then echo "$(date '+%m-%d %H:%M') dozor: $stan; zmiany:$zm"; last="$stan"; fi
  sleep 30
done

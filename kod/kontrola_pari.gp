\\ Kontrola Etap 0 (ULTRAPLAN.md §5/§6 Etap 0; B §4; .claude/rules/obliczenia.md).
\\ Cel: odtworzenie pierwszych zer zeta(s) i L(s, chi_{-4}) (funkcja beta Dirichleta,
\\ D = -4, h = 1) w PARI/GP, do porownania z druga implementacja (kod/kontrola_arb.c).
\\ Metoda lfunzeros jest naiwna (dokumentacja PARI: "may miss some zeros") - to jest
\\ tylko kontrola uruchomieniowa Etapu 0, NIE certyfikowane zliczanie z B §4 (Z3).
\\
\\ Uruchomienie: gp -q kontrola_pari.gp
\\ Srodowisko przy pierwszym uruchomieniu (2026-10-14, WSL Ubuntu 26.04 "resolute"):
\\ pari-gp 2.17.3-1 (apt, universe)

default(realprecision, 38);
print("PARI/GP version: ", version());
print("");

print("== zeta(s): zera, T<=30 (lfunzeros(1,30)) ==");
print(lfunzeros(1, 30));
print("");

print("== L(s,chi_-4) = beta Dirichleta: zera, T<=30 (lfuncreate(-4)) ==");
Lbeta = lfuncreate(-4);
print(lfunzeros(Lbeta, 30));

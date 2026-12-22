\\ Wartosci referencyjne PARI lfunqf dla form (a,b,c) (20.10.2026 III) do walidacji kod/zq_rot_abc.c
\\ (ewaluator z obroconym konturem dla dowolnej formy calkowitej, kod/zq_rot.h). lfunqf wymaga macierzy
\\ calkowitej. KONWENCJA (sprawdzona 20.10.2026 wobec Arb przy s = 2+3i, 20 cyfr): lfunqf(G) = Z_Q dla
\\ Q(x) = x~ G x / 2, gdy G jest parzysta; macierz nieparzysta PARI podwaja (lfunqf([1,0;0,5]) = lfunqf([2,0;0,10])
\\ = Z dla m^2 + 5 n^2). Dla formy (a,b,c) uzywamy wiec G = [2a,b;b,2c] BEZ dodatkowego czynnika.
\\ Tozsamosci sum klas (ZNANE: suma po klasach zeta(s,C) = zeta_K(s), Z_Q = w zeta(s,[Q]), w = 2):
\\   D = -23 (h = 3): Z(1,1,6) + 2 Z(2,1,3) = 2 zeta(s) L(s, chi_-23);
\\   D = -56 (h = 4, Cl = Z/4): Z(1,0,14) + Z(2,0,7) + 2 Z(3,2,5) = 2 zeta L(chi_-56);
\\                            rodzaj glowny: Z(1,0,14) + Z(2,0,7) = zeta L(chi_-56) + L(chi_8) L(chi_-7).
\\ Uruchomienie (WSL, z katalogu glownego): gp -q kod/kontrola_abc_pari.gp > out/kontrola_abc_pari.txt
default(realprecision, 25);
Z(M, s) = lfun(lfunqf(M), s);
foreach([0.5 + 10*I, 0.8 + 100*I, 2.0 + 3*I, 0.5 + 300*I], s, {
  print("s = ", s);
  print("  (1,0,5)  [D=-20]: ", Z([2,0;0,10], s));
  print("  (1,1,4)  [D=-15]: ", Z([2,1;1,8], s));
  print("  (1,1,6)  [D=-23]: ", Z([2,1;1,12], s));
  print("  (1,3,8)  [D=-23, rownowazna (1,1,6)]: ", Z([2,3;3,16], s));
  print("  (2,1,3)  [D=-23]: ", Z([4,1;1,6], s));
  print("  suma klas -23: ", Z([2,1;1,12], s) + 2*Z([4,1;1,6], s), "  vs 2 zeta L(-23): ", 2*zeta(s)*lfun(lfuncreate(-23), s));
  print("  (1,1,8)  [D=-31]: ", Z([2,1;1,16], s));
  print("  (1,1,15) [D=-59]: ", Z([2,1;1,30], s));
  print("  (1,0,14) [D=-56]: ", Z([2,0;0,28], s));
  print("  rodzaj glowny -56: ", Z([2,0;0,28], s) + Z([4,0;0,14], s), "  vs zeta L(-56) + L(8) L(-7): ", zeta(s)*lfun(lfuncreate(-56), s) + lfun(lfuncreate(8), s)*lfun(lfuncreate(-7), s));
});

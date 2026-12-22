\\ Kontrola B par.4 / obliczenia.md: Z^4 odtwarza strukture Z_4(s) = 8 (1 - 4^(1-s)) zeta(s) zeta(s-1)
\\ (B par.1, "kontrole numeryczne z raportu"). Tozsamosc sprawdzana w PARI lfunqf na
\\ macierzy 4x4 w kilku punktach; przewidywane liczby zer w [-1,3] x [0.05, T] (konwencja
\\ kod/z3_pari.gp, prosta krytyczna Re s = 1): N_on = #{k >= 1: 2 pi k / log 4 <= T}
\\ (zera 1 - 4^(1-s) = 0, na prostej Re s = 1), N_off = 2 N_zeta(T) (zera zeta(s) na
\\ Re s = 1/2 i zeta(s-1) na Re s = 3/2 - oba POZA prosta Re s = 1).
\\ Uruchomienie: gp -q kontrola_z4_pari.gp
default(realprecision, 25);
L4 = lfunqf(matid(4));
print("waga k = ", L4[4], " (oczekiwane 2); lfuncheckfeq = ", lfuncheckfeq(L4));
{
  foreach([2.5, 1.3 + 7*I, 0.4 + 23.1*I, 1 + 50*I], s,
    my(a = lfun(L4, s), b = 8*(1 - 4^(1-s))*zeta(s)*zeta(s-1));
    print("s=", s, ": lfunqf = ", a, "  8(1-4^(1-s))zeta(s)zeta(s-1) = ", b, "  |roznica| = ", abs(a - b)));
  foreach([40, 100], T,
    my(non = floor(T*log(4)/(2*Pi)), nz = #lfunzeros(1, T));
    print("T=", T, ": przewidywane N_on = ", non, ", N_off = 2 N_zeta(T) = ", 2*nz, ", N_tot = ", non + 2*nz,
          "  (RAPORT1 5.2 dla |Im s| < 40: 40/16/24, czyli 20/8/12 dla Im s > 0)"));
}

\\ Kontrola krzyzowa: PARI/GP (lfunqf) vs kod/zq_epstein.h (Arb, metoda theta +
\\ niepelna gamma). Druga niezalezna implementacja z B par.4 (Weryfikacja) dla
\\ samego obliczenia Z_Q(s) - zob. zq_epstein.h dla wyprowadzenia formuly Arb.
\\ Uruchomienie: gp -q kontrola_zq_pari.gp

default(realprecision, 30);

print("== lam2=1 (D=-4, h=1): Z_Q(1/2) i Z_Q(2) ==");
L1 = lfunqf(Mat([1,0;0,1]));
print("Z_Q(1/2) = ", lfun(L1, 0.5), "  (Arb: -3.9002649200019558828)");
print("Z_Q(2)   = ", lfun(L1, 2),   "  (Arb: 6.0268120396919401235)");
print("");

print("== Zbior eksploracyjny (B par.3/par.9), Z_Q(1/2+10i) ==");
s = 0.5 + 10*I;
L5  = lfunqf(Mat([1,0;0,5]));
L6  = lfunqf(Mat([1,0;0,6]));
L21 = lfunqf(Mat([1,0;0,21]));
print("lam2=5  (D=-20): ", lfun(L5,  s), "  (Arb: 2.9511095555479667865 - 0.61400590309833294236*I)");
print("lam2=6  (D=-24): ", lfun(L6,  s), "  (Arb: 1.5572295873718566592 - 3.1906057994221804830*I)");
print("lam2=21 (D=-84): ", lfun(L21, s), "  (Arb: 1.6734525068985375013 - 3.2666517024897624351*I)");
print("");
print("Wynik 2026-10-14: zgodnosc do ~20 cyfr we wszystkich przypadkach (zob. ULTRAPLAN).");

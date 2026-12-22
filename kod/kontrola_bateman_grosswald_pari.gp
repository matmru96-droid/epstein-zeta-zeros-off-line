\\ Ostry prog zer rzeczywistych Batemana-Grosswalda/Low (B par.1): dla Q = m^2 + lam2 n^2
\\ parametr k = lam; Z_Q(1/2) < 0 i brak zer rzeczywistych w (0,1) dla k < k* = 4 pi e^-gamma
\\ = 7.0555 (lam2 <= 49), Z_Q(1/2) > 0 i para zer symetryczna wzgledem 1/2 dla lam2 >= 50.
\\ Wynik 14.10.2026 (PARI 2.17.3, realprecision 30; NUMERYCZNE, jedna implementacja):
\\   lam2=30: Z_Q(1/2)=-0.5064, brak;  37: -0.2967, brak;  49: -0.0158, brak;
\\   50: +0.00441, zera 0.471288, 0.528712;  57: +0.1354, zera 0.345349, 0.654651.
\\ Uruchomienie: gp -q kontrola_bateman_grosswald_pari.gp   (ok. 8 s)
default(realprecision, 30);
{
  print("k* = 4*Pi*exp(-Euler) = ", 4*Pi*exp(-Euler), "   k*^2 = ", (4*Pi*exp(-Euler))^2);
  foreach([30, 37, 49, 50, 57], lam2,
    my(L = lfunqf(Mat([1,0;0,lam2])), v = real(lfun(L, 0.5)), vals = vector(999, j, real(lfun(L, j/1000))), zr = []);
    for(j=1, 998, if(vals[j]*vals[j+1] < 0, zr = concat(zr, [solve(X = j/1000, (j+1)/1000, real(lfun(L, X)))])));
    print("lam2=", lam2, " (k=", sqrt(lam2), "): Z_Q(1/2) = ", v, "   zera rzeczywiste w (0,1): ", zr)
  );
}

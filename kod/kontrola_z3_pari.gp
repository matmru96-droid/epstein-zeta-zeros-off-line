\\ Z3 = dzeta sieci Z^3 (B par.1: Z3(s) = sum r3(n) n^-s, rownanie funkcyjne s <-> 3/2-s,
\\ prosta Re s = 3/4) przez PARI lfunqf na macierzy 3x3. Dwa testy (NUMERYCZNE, jedna
\\ implementacja, bez certyfikatu):
\\  (1) zero Travenca-Samaja (arXiv:1909.07112, d=3), przeliczone do konwencji projektu
\\      s_proj = s_TS/2: s0 = 0.0555949 + 13.5139406 i;
\\  (2) zera na prostej do t=40 (lfunzeros, naiwne) i winding w [-1,3]x[0.05,40]
\\      - porownanie z RAPORT1 5.2 (Z^3: 40/20/20 dla |Im s|<40, czyli 20/10/10 dla Im s>0)
\\      i z B par.1 ("5 zer poza prosta" = 5 par (rho, 3/2 - rho~)).
\\ Wynik 14.10.2026: waga 3/2, lfuncheckfeq = -126; |Z3(s0)| = 1.1e-6 przy skali 4-5;
\\   10 zer na prostej (5.223 ... 38.185); winding 20/20 => N_off = 10. Zgodne z raportem.
\\ Uruchomienie: gp -q kontrola_z3_pari.gp   (ok. 10 s)
default(realprecision, 30);
wrap(d) = { while(d > Pi, d -= 2*Pi); while(d < -Pi, d += 2*Pi); d };
wind(L, sl, sr, tb, tt, nx, ny) =
{
  my(pts = [], tot = 0, prev, cur, mx = 0, d);
  for(i=0, nx, pts = concat(pts, [sl + (sr-sl)*i/nx + I*tb]));
  for(i=1, ny, pts = concat(pts, [sr + I*(tb + (tt-tb)*i/ny)]));
  for(i=1, nx, pts = concat(pts, [sr - (sr-sl)*i/nx + I*tt]));
  for(i=1, ny, pts = concat(pts, [sl + I*(tt - (tt-tb)*i/ny)]));
  pts = concat(pts, [pts[1]]);
  prev = arg(lfun(L, pts[1]));
  for(k=2, #pts, cur = arg(lfun(L, pts[k])); d = wrap(cur - prev); if(abs(d) > mx, mx = abs(d)); tot += d; prev = cur);
  [tot/(2*Pi), mx]
};
{
  my(L3 = lfunqf(Mat([1,0,0;0,1,0;0,0,1])), s0 = 0.0555949 + 13.5139406*I, z, w1, w2);
  print("Ldata: waga k = ", L3[4], " (oczekiwane 3/2); lfuncheckfeq = ", lfuncheckfeq(L3));
  print("|Z3(s0)| w zerze TS (konw. projektu) = ", abs(lfun(L3, s0)), "   skala obok: |Z3(3/4+13.514i)| = ", abs(lfun(L3, 3/4 + 13.5139406*I)));
  z = lfunzeros(L3, 40);
  print("zera na prostej Re s=3/4, 0<t<40 (lfunzeros): ", #z);
  print(z);
  w1 = wind(L3, -1, 3, 0.05, 40, 80, 800);
  w2 = wind(L3, -1, 3, 0.05, 40, 160, 1600);
  print("N_tot w [-1,3]x[0.05,40] = ", round(w1[1]), " / ", round(w2[1]), "  (max|dArg|=", w1[2], ")   N_off = ", round(w1[1]) - #z);
}

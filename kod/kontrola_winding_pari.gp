\\ Druga, niezalezna implementacja zliczania zer z kod/zq_zeros.c (B par.4:
\\ dwie implementacje): PARI/GP, Z_Q = lfun(lfunqf(Q)), ten sam kontur i ta sama
\\ konwencja (prostokat [SL,SR]x[DELTA,T], kontur przeciwnie do wskazowek,
\\ N_on z lfunzeros, N_off = N_tot - N_on). Z_Q ma te same zera co Lambda_Q dla
\\ Im s>0; jedyny biegun s=1 lezy poza prostokatem (DELTA>0). Argument z arg()
\\ WARTOSCI (nie kuli) - to wlasnie ominelo blad z zq_zeros.c (ULTRAPLAN par.8.2).
\\ lfunzeros jest naiwne (dokumentacja PARI) - liczba zer na prostej do
\\ potwierdzenia zmianami znaku w C (zq_zeros.c); 14.10.2026 zgodne (10/10/16).
\\ Uruchomienie: gp -q kontrola_winding_pari.gp   (ok. 10-20 s)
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
  my(T = 20, DELTA = 0.05, SL = -2, SR = 3);
  print("Prostokat [", SL, ",", SR, "] x [", DELTA, ",", T, "], 40/161 i 80/321 probek (poziome/pionowe brzegi)");
  foreach([5, 6, 21], lam2,
    my(L = lfunqf(Mat([1,0;0,lam2])), non = #lfunzeros(L, T), w1 = wind(L, SL, SR, DELTA, T, 40, 161), w2 = wind(L, SL, SR, DELTA, T, 80, 321));
    print("lam2=", lam2, " (D=", -4*lam2, "): N_on=", non, "  N_tot=", round(w1[1]), " / ", round(w2[1]), "  (", w1[1], "; max|dArg|=", w1[2], ")  N_off=", round(w1[1]) - non)
  );
}

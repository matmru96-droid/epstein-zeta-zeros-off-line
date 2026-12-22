\\ Rozszerzenie zliczania (kontrola_winding_pari.gp) do T = 50 i 100 dla zbioru
\\ eksploracyjnego (lam2 = 5, 6, 21), PARI jako jedyna implementacja (pilot P1b,
\\ NUMERYCZNE, bez certyfikatu; przy T = 20 druga implementacja to kod/zq_zeros.c).
\\ Prostokat [-2,3]x[0.05,T], N_on z lfunzeros (divz 8 i 32), N_tot przy 40 i 80
\\ probkach na brzeg poziomy (pionowe proporcjonalnie).
\\ Wynik 14.10.2026 (49 s): T=50: 32/42/10, 35/43/8, 47/53/6; T=100: 79/105/26,
\\   84/108/24, 110/128/18 (N_on/N_tot/N_off dla lam2 = 5, 6, 21); max|dArg| <= 1.24.
\\ Uruchomienie: gp -q kontrola_winding_T_pari.gp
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
  my(DELTA = 0.05, SL = -2, SR = 3);
  foreach([50, 100], T,
    foreach([5, 6, 21], lam2,
      my(L = lfunqf(Mat([1,0;0,lam2])), non8 = #lfunzeros(L, T), non32 = #lfunzeros(L, T, 32), ny = round(40*(T-DELTA)/(SR-SL)) + 2, w1 = wind(L, SL, SR, DELTA, T, 40, ny), w2 = wind(L, SL, SR, DELTA, T, 80, 2*ny));
      print("T=", T, " lam2=", lam2, " (D=", -4*lam2, "): N_on=", non8, " (divz32: ", non32, ")  N_tot=", round(w1[1]), " / ", round(w2[1]), "  (max|dArg|=", w1[2], ")  N_off=", round(w1[1]) - non8, "  N_off/N_tot=", (round(w1[1]) - non8)/round(w1[1]) * 1.0)
    )
  );
}

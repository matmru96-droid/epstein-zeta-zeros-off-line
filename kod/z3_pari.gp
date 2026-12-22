\\ z3_pari.gp - Z3 (poziom 1), IMPLEMENTACJA 1 (PARI/GP lfunqf): zliczanie i
\\ lokalizacja zer Z_Q(s) dla formy kwadratowej Mq, bez certyfikatu (probkowanie),
\\ niezaleznie od implementacji 2 (kod/zq_cert.c, Arb, rozklad rodzajowy).
\\ Przed read() ustaw: Mq (macierz Grama), cen (srodek prostej krytycznej: 1/2 dla
\\ form binarnych, 3/4 dla Z^3, 1 dla Z^4), sR (prawy brzeg; lewy = 2 cen - sR),
\\ T, tag (napis do nazw plikow), opcjonalnie DELTA (0.05), HSTEP (krok
\\ probkowania bokow poziomych, 0.01), VSTEP (pionowych, 0.05).
\\ Przyklad: echo 'Mq=Mat([1,0;0,5]); cen=1/2; sR=2; T=1000; tag="D-20"; read("kod/z3_pari.gp")' | gp -q
\\ Konwencja jak w kod/zq_cert.c: prostokat [2cen-sR, sR] x [DELTA, T], N_on z
\\ lfunzeros (naiwne, dokumentacja PARI: "may miss some zeros"), N_tot z windingu,
\\ N_off = N_tot - N_on; zera poza prosta z Newtona z siatki startow w prawej
\\ polowie (Re s > cen), lustra 2cen - conj(rho) domyslne.
\\ Wyjscie: out/z3_pari_<tag>_T<T>.txt (podsumowanie), ..._off.txt (re im, Re > cen),
\\ ..._on.txt (zera na prostej z lfunzeros).
default(realprecision, 30);
if (type(DELTA) == "t_POL", DELTA = 0.05);
if (type(HSTEP) == "t_POL", HSTEP = 0.01);
if (type(VSTEP) == "t_POL", VSTEP = 0.05);
sL = 2*cen - sR;
t0 = getwalltime();
L = lfunqf(Mq);
Li = lfuninit(L, [cen, sR - cen, T + 1], 1);
tinit = (getwalltime() - t0)/1000.;
wrap(d) = { while(d > Pi, d -= 2*Pi); while(d < -Pi, d += 2*Pi); d };
\\ winding z probkowaniem: nh probek na bok poziomy, nv na pionowy
wind(sl, sr, tb, tt, nh, nv) =
{
  my(tot = 0, prev, cur, mx = 0, d, pts = vector(2*nh + 2*nv + 1));
  for(i = 0, nh - 1, pts[i + 1] = sl + (sr - sl)*i/nh + I*tb);
  for(i = 0, nv - 1, pts[nh + i + 1] = sr + I*(tb + (tt - tb)*i/nv));
  for(i = 0, nh - 1, pts[nh + nv + i + 1] = sr - (sr - sl)*i/nh + I*tt);
  for(i = 0, nv - 1, pts[2*nh + nv + i + 1] = sl + I*(tt - (tt - tb)*i/nv));
  pts[2*nh + 2*nv + 1] = pts[1];
  prev = arg(lfun(Li, pts[1]));
  for(k = 2, #pts, cur = arg(lfun(Li, pts[k])); d = wrap(cur - prev); if(abs(d) > mx, mx = abs(d)); tot += d; prev = cur);
  [tot/(2*Pi), mx]
};
nh = ceil((sR - sL)/HSTEP); nv = ceil((T - DELTA)/VSTEP);
w1 = wind(sL, sR, DELTA, T, nh, nv);
w2 = wind(sL, sR, DELTA, T, 2*nh, 2*nv);
twind = (getwalltime() - t0)/1000.;
zon = lfunzeros(Li, T);
zon = select(x -> x >= DELTA, zon);
non = #zon;
tzeros = (getwalltime() - t0)/1000.;
\\ Newton z siatki startow
newton(s0) =
{
  my(s = s0, f, df, st);
  for(it = 1, 25,
    if (real(s) < sL || real(s) > sR || imag(s) < 0 || imag(s) > T + 1, return(0));
    f = lfun(Li, s); df = lfun(Li, s, 1);
    if (df == 0, return(0));
    st = f/df; s -= st;
    if (abs(st) < 1e-20, return(s)));
  0
};
offs = List();
isnew(r) = { for(k = 1, #offs, if(abs(offs[k] - r) < 1e-9, return(0))); 1 };
sigs = [cen + 0.03, cen + 0.1, cen + 0.25, cen + 0.45, cen + 0.7, cen + 1.0, cen + 1.3];
{
  for(k = 0, ceil((T - DELTA)/0.5),
    my(tt = DELTA + 0.5*k);
    for(j = 1, #sigs,
      my(r = newton(sigs[j] + I*tt));
      if (r != 0 && real(r) > cen + 1e-8 && real(r) < sR && imag(r) >= DELTA && imag(r) <= T && abs(lfun(Li, r)) < 1e-12 && isnew(r), listput(offs, r))));
}
offs = vecsort(Vec(offs), (a, b) -> sign(imag(a) - imag(b)));
tnewton = (getwalltime() - t0)/1000.;
ntot = round(w1[1]);
fname = concat(["out/z3_pari_", tag, "_T", Str(T)]);
{
  my(fo = fileopen(concat(fname, ".txt"), "w"));
  filewrite(fo, concat(["# z3_pari.gp, PARI/GP ", version(), ", realprecision 30, ", Str(Mq)]));
  filewrite(fo, concat(["# prostokat [", Str(sL), ",", Str(sR), "] x [", Str(DELTA), ",", Str(T), "], HSTEP=", Str(HSTEP), " VSTEP=", Str(VSTEP)]));
  filewrite(fo, concat(["# czasy [s]: lfuninit ", Str(tinit), ", winding ", Str(twind - tinit), ", lfunzeros ", Str(tzeros - twind), ", newton ", Str(tnewton - tzeros)]));
  filewrite(fo, concat(["N_tot (winding nh,nv) = ", Str(w1[1]), " -> ", Str(ntot), "  max|dArg| = ", Str(w1[2])]));
  filewrite(fo, concat(["N_tot (winding 2nh,2nv) = ", Str(w2[1]), " -> ", Str(round(w2[1])), "  max|dArg| = ", Str(w2[2])]));
  filewrite(fo, concat(["N_on (lfunzeros) = ", Str(non)]));
  filewrite(fo, concat(["N_off = N_tot - N_on = ", Str(ntot - non)]));
  filewrite(fo, concat(["zera poza prosta z Newtona (Re > cen; pary z lustrami) = ", Str(#offs), " -> 2x = ", Str(2*#offs)]));
  filewrite(fo, concat(["ZGODNOSC: ", if(ntot == non + 2*#offs && round(w2[1]) == ntot && w1[2] < 2 && w2[2] < 2, "TAK (N_tot = N_on + 2*#Newton, oba windingi zgodne)", "NIE - zob. liczby")]));
  fileclose(fo);
  fo = fileopen(concat(fname, "_off.txt"), "w");
  for(k = 1, #offs, filewrite(fo, concat([Str(real(offs[k])), " ", Str(imag(offs[k]))])));
  fileclose(fo);
  fo = fileopen(concat(fname, "_on.txt"), "w");
  for(k = 1, #zon, filewrite(fo, Str(zon[k])));
  fileclose(fo);
}
print(tag, " T=", T, ": N_tot=", ntot, " (", w1[1], "; 2x: ", w2[1], "; max|dArg| ", w1[2], "/", w2[2], ")  N_on=", non, "  N_off=", ntot - non, "  Newton pary=", #offs, "  czas=", tnewton, " s");

\\ z3_pari_weryfikacja_abc.gp - wariant kod/z3_pari_weryfikacja.gp dla FORM (a,b,c) (20.10.2026 III):
\\ L = lfunqf([2a,b;b,2c]) (macierz parzysta; PARI: Q(x) = x~ G x / 2 dla G parzystej, wiec to Z_Q formy (a,b,c);
\\ zera i lfunhardy nie zaleza od normalizacji), pliki Arb out/zq_cert_Dq<a>_<b>_<c>_T<T>_zeros.csv.
\\ IMPLEMENTACJA 1 (PARI/GP lfunqf) w trybie weryfikacji listy
\\ zer z implementacji 2 (Arb, kod/zq_cert.c): niezaleznie liczy N_tot (winding
\\ probkowany, dwie rozdzielczosci), N_on (lfunzeros) i dla KAZDEGO zera z listy Arb
\\ (out/zq_cert_D<D>_T<T>_zeros.csv) sprawdza: zera poza prosta - Newton (pochodna
\\ roznicowa) startujacy z wartosci Arb zbiega do punktu odleglego < 1e-9 i |Z_Q| < 1e-10;
\\ zera na prostej - zmiana znaku Re Lambda_Q(1/2+it) (lfunhardy) na przedziale Arb
\\ [t-err, t+err] rozszerzonym do 1e-6. Powod trybu weryfikacji (15.10.2026): Newton z
\\ siatki w PARI (kod/z3_pari.gp) kosztuje ~5 h na forme przy T = 1000 (pochodna lfun
\\ ~150 ms przy t ~ 900), a lista Arb jest certyfikowana - PARI potwierdza ja niezaleznie.
\\ Przed read() ustaw: qa, qb, qc, T. Uruchomienie:
\\   echo 'qa=1; qb=1; qc=6; T=100; read("kod/z3_pari_weryfikacja_abc.gp")' | gp -q
\\ Wyjscie: out/z3_pari_wer_Dq<a>_<b>_<c>_T<T>.txt
default(realprecision, 30);
D = qb^2 - 4*qa*qc; if (type(Dstr) != "t_STR", Dstr = concat(["q", Str(qa), "_", Str(qb), "_", Str(qc)])); DELTA = 0.05; sR = 2; sL = -1;
\\ 20.10 V (P9): dla przebiegow metoda rodzajowa (pliki out/zq_cert_D<D>_T<T>_zeros.csv) ustaw przed read() Dstr="<D>", np.
\\   echo 'qa=1; qb=1; qc=9; T=1000; Dstr="-35"; read("kod/z3_pari_weryfikacja_abc.gp")' | gp -q   (forma glowna D=-35: (1,1,9))
t0 = getwalltime();
L = lfunqf([2*qa, qb; qb, 2*qc]);
Li = lfuninit(L, [1/2, sR - 1/2, T + 1]);
wrap(d) = { while(d > Pi, d -= 2*Pi); while(d < -Pi, d += 2*Pi); d };
wind(nh, nv) =
{
  my(tot = 0, prev, cur, mx = 0, d, pts = vector(2*nh + 2*nv + 1));
  for(i = 0, nh - 1, pts[i + 1] = sL + (sR - sL)*i/nh + I*DELTA);
  for(i = 0, nv - 1, pts[nh + i + 1] = sR + I*(DELTA + (T - DELTA)*i/nv));
  for(i = 0, nh - 1, pts[nh + nv + i + 1] = sR - (sR - sL)*i/nh + I*T);
  for(i = 0, nv - 1, pts[2*nh + nv + i + 1] = sL + I*(T - (T - DELTA)*i/nv));
  pts[2*nh + 2*nv + 1] = pts[1];
  prev = arg(lfun(Li, pts[1]));
  for(k = 2, #pts, cur = arg(lfun(Li, pts[k])); d = wrap(cur - prev); if(abs(d) > mx, mx = abs(d)); tot += d; prev = cur);
  [tot/(2*Pi), mx]
};
nh = ceil((sR - sL)/0.01); nv = ceil((T - DELTA)/0.05);
w1 = wind(nh, nv); w2 = wind(2*nh, 2*nv);
twind = (getwalltime() - t0)/1000.;
zon = select(x -> x >= DELTA, lfunzeros(Li, T));
tz = (getwalltime() - t0)/1000.;
\\ lista Arb
fname = concat(["out/zq_cert_D", Dstr, "_T", Str(T), "_zeros.csv"]);
lines = readstr(fname);
on_ok = 0; on_bad = 0; off_ok = 0; off_bad = 0; off_tot = 0; on_tot = 0; maxd = 0; badlist = List();
hz(t) = real(lfunhardy(Li, t));
newt(s0) = { my(s = s0, f, df, st, hh = 1e-7); for(it = 1, 12, f = lfun(Li, s); df = (lfun(Li, s + hh) - f)/hh; if(df == 0, return(0)); st = f/df; s -= st; if(abs(st) < 1e-14, return(s))); s };
{
  for(k = 2, #lines,
    my(v = strsplit(lines[k], ","));
    if (#v < 5, next);
    if (v[1] == "on",
      on_tot++;
      my(t = eval(v[3]), e = max(eval(v[4]), 1e-6), a = hz(t - e), b = hz(t + e));
      if (a*b < 0, on_ok++, on_bad++; listput(badlist, [t, "on"])),
      my(re = eval(v[2]), im = eval(v[3]));
      if (re > 1/2,
        off_tot++;
        my(r = newt(re + I*im), dd = abs(r - (re + I*im)));
        if (dd > maxd, maxd = dd);
        if (r != 0 && dd < 1e-9 && abs(lfun(Li, r)) < 1e-10, off_ok++, off_bad++; listput(badlist, [re, im, "off"])))));
}
tv = (getwalltime() - t0)/1000.;
ntot = round(w1[1]);
{
  my(fo = fileopen(concat(["out/z3_pari_wer_D", Dstr, "_T", Str(T), ".txt"]), "w"));
  filewrite(fo, concat(["# z3_pari_weryfikacja.gp, PARI/GP ", Str(version()), ", realprecision 30, forma=", Dstr, " D=", Str(D), ", prostokat [", Str(sL), ",", Str(sR), "] x [", Str(DELTA), ",", Str(T), "]"]));
  filewrite(fo, concat(["# czasy [s]: winding ", Str(twind), ", lfunzeros ", Str(tz - twind), ", weryfikacja listy ", Str(tv - tz)]));
  filewrite(fo, concat(["N_tot (winding) = ", Str(w1[1]), " / ", Str(w2[1]), " -> ", Str(ntot), "  max|dArg| = ", Str(w1[2]), " / ", Str(w2[2])]));
  filewrite(fo, concat(["N_on (lfunzeros) = ", Str(#zon), "   N_off = ", Str(ntot - #zon)]));
  filewrite(fo, concat(["lista Arb: na prostej ", Str(on_tot), " (potwierdzone zmiana znaku lfunhardy: ", Str(on_ok), ", NIE: ", Str(on_bad), "); poza prosta (Re>1/2) ", Str(off_tot), " (potwierdzone Newtonem: ", Str(off_ok), ", NIE: ", Str(off_bad), "); max |rho_PARI - rho_Arb| = ", Str(maxd)]));
  filewrite(fo, concat(["ZGODNOSC: ", if(ntot == #zon + 2*off_tot && on_tot == #zon && on_bad == 0 && off_bad == 0 && round(w2[1]) == ntot, "TAK", "NIE"), "  (N_tot_PARI = N_on_PARI + 2*pary_Arb: ", Str(ntot == #zon + 2*off_tot), "; N_on_PARI = N_on_Arb: ", Str(on_tot == #zon), ")"]));
  if (#badlist > 0, filewrite(fo, concat(["niepotwierdzone: ", Str(Vec(badlist))])));
  fileclose(fo);
}
print("D=", D, " T=", T, ": N_tot=", ntot, " (", w1[1], " / ", w2[1], ") N_on=", #zon, " N_off=", ntot - #zon, " | Arb: on ", on_tot, " (ok ", on_ok, "), off ", off_tot, " (ok ", off_ok, ") maxd=", maxd, " czas=", tv, " s");

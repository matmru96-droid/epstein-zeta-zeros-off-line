\\ Wartosci referencyjne PARI lfunqf do walidacji kod/zq_genus.c (D = -8, -40, -840
\\ przy s = 1/2 + 10 i; D = -20 przy t = 1000). Uruchomienie: gp -q kontrola_genus_pari.gp
default(realprecision, 25);
s = 0.5 + 10*I;
foreach([2, 10, 210], lam2, print("lam2=", lam2, " (D=", -4*lam2, "): ", lfun(lfunqf(Mat([1,0;0,lam2])), s)));
print("lam2=5, Z_Q(1/2+1000i) = ", lfun(lfunqf(Mat([1,0;0,5])), 0.5 + 1000*I));

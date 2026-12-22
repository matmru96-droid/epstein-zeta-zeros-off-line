/* zq_sur_koszt.c - diagnoza kosztu krokow 2-5 w trybie sur (M2), ULTRAPLAN par.10.4 (d), 20.10.2026.
 * Dolacza zq_cert.c (main przemianowany), wiec uzywa TYCH SAMYCH funkcji ewaluacji (zq_sur_jet, Zpt, Zacb).
 * Kompilacja (WSL, z katalogu glownego):
 *   gcc -O2 -w -I kod -o kod/zq_sur_koszt kod/zq_sur_koszt.c -lflint -lmpfr -lgmp -lm
 * Uzycie: kod/zq_sur_koszt D ziarno sigma tryb [argumenty]
 *   tryb A: koszt i promien JEDNEJ enklozury Z_sur: A D s sigma   (tabela t x r, prec 64/128/256)
 *   tryb B: algorytm boku pionowego (kopia seg_arg z licznikami; kawalki poczatkowe `chunk`, domyslnie 0.5 jak w zq_cert.c
 *           przed zmiana z 20.10.2026, nowa wartosc 0.0625) w oknach:
 *           B D s sigma ta tb limitCPU [chunk]  - liczniki enklozur, podzialow, glebokosc, rozklad promieni
 *   tryb C: bok poziomy t = t0 (sigma od sigL do sigR) dawnym algorytmem: C D s sigma t0 limitCPU
 *   tryb D: jedna enklozura (kierunek poziomy lub pionowy 'v'; 'o' = Z_Q zwykly): D D s sigma sigma0 t0 r [h|v] [o]
 *   tryb E: rozbicie kosztu zq_sur_jet na zeta/L/Gamma/pow dla kuli poziomej: E D s sigma sigma0 t0 r
 *   tryb V: zamkniecie certyfikatu w pasmie: V D s sigma ta tb (kroki 6, 7b, certyfikacja par, winding bloku vs N_on + N_off)
 *   tryb S: kontrola symetrii Z_sur(1 - conj s) = conj Z_sur(s): S D s sigma
 *   zmienna ORD=<sigR> (np. ORD=1.5) przelacza tryby B/C na zwykly Z_Q (kroki 2-5 przebiegow T = 10^4) ze straznikiem szerokich kul
 * Czas = czas CPU procesu (clock), nie zegar scienny (maszyna jest obciazona). */
#define main zq_cert_main_unused
#include "zq_cert.c"
#undef main

static double cpu(void) { return (double) clock() / CLOCKS_PER_SEC; }

static void
init_sur(long D, long seed, double sg)
{
    int k;
    if (!zq_genus_init(&Z, D)) { fprintf(stderr, "zla D\n"); exit(1); }
    a1 = (D == -4) ? 4 : 2;
    sur = 1; sur_seed = seed; sprintf(sfx, "_sur%ld", seed); nsgs = 9;
    sm_x = (unsigned long long) seed * 0x9E3779B97F4A7C15ULL + 20261019ULL;
    for (k = 0; k < Z.npairs; k++) tau[k] = 20.0 + 30.0 * sm_next();
    sigR = sg; sigL = 1.0 - sg;
    guard_on = 1;      /* straznik szerokich kul jak w zq_cert (bez niego tryb V przy t > ok. 1000 - tau wisi); ZQ_GUARD=0 w srodowisku wylacza */
    if (getenv("ZQ_GUARD")) guard_on = atoi(getenv("ZQ_GUARD"));
}

static double
log2mag(const mag_t m) { return mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m); }

/* promien zespolonej kuli (hypot promieni) i |srodek| jako log2 */
static void
ball_stats(const acb_t z, double *l2rad, double *l2mid, int *has0)
{
    mag_t r, m; acb_t c; arb_t a;
    mag_init(r); mag_init(m); acb_init(c); arb_init(a);
    mag_hypot(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
    acb_get_mid(c, z); acb_abs(a, c, 64); arb_get_mag(m, a);
    *l2rad = log2mag(r); *l2mid = log2mag(m); *has0 = acb_contains_zero(z);
    mag_clear(r); mag_clear(m); acb_clear(c); arb_clear(a);
}

static void
mode_A(double sg)
{
    double ts[5] = {30, 100, 300, 600, 1000}, rs[6] = {0, 0.25, 0.125, 0.05, 0.02, 0.005};
    long precs[3] = {64, 128, 256}; int ip, it, ir, i, reps;
    acb_t s, f; acb_init(s); acb_init(f);
    printf("# tryb A: Z_sur, D=%ld (h=%d), sigma=%g; kolumny: prec t r  CPU/enkl[ms]  log2|mid|  log2(rad/|mid|)  zawiera0\n", Z.D, Z.npairs, sg);
    for (ip = 0; ip < (getenv("A_NPREC") ? atoi(getenv("A_NPREC")) : 3); ip++)
    {
        prec = precs[ip];
        for (it = 0; it < 5; it++)
            for (ir = 0; ir < 6; ir++)
            {
                double l2r, l2m, t0, t1; int h0;
                acb_set_d_d(s, sg, ts[it]);
                if (rs[ir] > 0) mag_set_d(arb_radref(acb_imagref(s)), rs[ir]);
                reps = 1; zq_sur_jet(f, s, 1);
                t0 = cpu(); for (i = 0; i < reps; i++) zq_sur_jet(f, s, 1); t1 = cpu();
                if (t1 - t0 < 0.05) { reps = (int) (0.2 / (t1 - t0 + 1e-6)) + 1; if (reps > 2000) reps = 2000; t0 = cpu(); for (i = 0; i < reps; i++) zq_sur_jet(f, s, 1); t1 = cpu(); }
                ball_stats(f, &l2r, &l2m, &h0);
                printf("prec=%3ld t=%6.1f r=%.3f  %9.3f ms  log2|mid|=%9.1f  log2(rad/|mid|)=%8.2f  %s\n",
                       (long) prec, ts[it], rs[ir], 1e3 * (t1 - t0) / reps, l2m, l2r - l2m, h0 ? "ZAWIERA 0" : "bez zera");
                fflush(stdout);
            }
    }
    prec = 64;
    acb_clear(s); acb_clear(f);
}

/* ---- tryb B: dawny algorytm (kopia seg_arg dla pionowego odcinka + liczniki) ---- */
static long c_enc, c_acc, c_split, c_s0, c_sang, c_sfa; static int c_maxd; static double c_t0, c_lim; static int c_abort;
static double c_chunk = 0.5; static long c_hist[64], c_hsplit[64]; static double c_rel_acc_sum[64]; static double c_rel_rej_min[64];

static int
seg_arg_i(arb_t dtot, int horiz, double fixed, double a, const acb_t fa, double b, const acb_t fb, int depth)
{
    acb_t s, f, q, fm; arb_t ang; int ok = 1; double l2r, l2m; int h0;
    double mid = 0.5 * (a + b), r = 0.5 * fabs(b - a);
    acb_init(s); acb_init(f); acb_init(q); acb_init(fm); arb_init(ang);
    if (cpu() - c_t0 > c_lim) { c_abort = 1; ok = 0; goto done; }
    if (horiz) { acb_set_d_d(s, mid, fixed); mag_set_d(arb_radref(acb_realref(s)), r); }
    else       { acb_set_d_d(s, fixed, mid); mag_set_d(arb_radref(acb_imagref(s)), r); }
    Zacb(f, s); c_enc++;
    ball_stats(f, &l2r, &l2m, &h0);
    if (!acb_contains_zero(f) && !acb_contains_zero(fa) && !acb_contains_zero(fb))
    {
        acb_div(q, fb, fa, prec);
        acb_arg(ang, q, prec);
        if (mag_cmp_2exp_si(arb_radref(ang), -1) < 0)
        {
            arb_add(dtot, dtot, ang, prec);
            c_acc++; c_hist[depth]++; c_rel_acc_sum[depth] += l2r - l2m;
            goto done;
        }
        c_sang++;
    }
    else if (acb_contains_zero(f)) c_s0++;
    else c_sfa++;
    if (depth >= MAXDEPTH) { ok = 0; goto done; }
    c_split++; c_hsplit[depth]++; if (depth + 1 > c_maxd) c_maxd = depth + 1;
    if (!h0 && l2r - l2m < c_rel_rej_min[depth]) c_rel_rej_min[depth] = l2r - l2m;
    if (horiz) Zpt(fm, mid, fixed); else Zpt(fm, fixed, mid);
    ok = seg_arg_i(dtot, horiz, fixed, a, fa, mid, fm, depth + 1);
    if (ok) ok = seg_arg_i(dtot, horiz, fixed, mid, fm, b, fb, depth + 1);
done:
    acb_clear(s); acb_clear(f); acb_clear(q); acb_clear(fm); arb_clear(ang);
    return ok;
}

static void
mode_B(double ta, double tb, double lim, double chunk)
{
    arb_t dr; acb_t f0, f1; double t, tn; int ok = 1, d; double used;
    arb_init(dr); acb_init(f0); acb_init(f1);
    c_enc = c_acc = c_split = c_s0 = c_sang = c_sfa = 0; c_maxd = 0; c_abort = 0; c_lim = lim; c_t0 = cpu(); c_chunk = chunk;
    for (d = 0; d < 64; d++) { c_hist[d] = c_hsplit[d] = 0; c_rel_acc_sum[d] = 0; c_rel_rej_min[d] = 1e300; }
    nevals = 0;
    Zpt(f0, sigR, ta);
    for (t = ta; t < tb - 1e-12 && ok; t = tn)
    {
        tn = (t + chunk >= tb - 1e-12) ? tb : t + chunk;
        Zpt(f1, sigR, tn);
        ok = seg_arg_i(dr, 0, sigR, t, f0, tn, f1, 0);
        acb_set(f0, f1);
    }
    used = cpu() - c_t0;
    printf("okno [%7.2f,%7.2f] sigma=%g: %s  CPU %.2f s  enklozur %ld (przyjete %ld, podzialow %ld: Z o 0 w kuli %ld, kat %ld, koniec ze 0 %ld), glebokosc max %d (krok min %.2e), ewaluacji (z punktowymi) %ld\n",
           ta, tb, sigR, c_abort ? "PRZERWANE (limit CPU)" : (ok ? "ok" : "BLAD"), used, c_enc, c_acc, c_split, c_s0, c_sang, c_sfa, c_maxd, chunk / pow(2.0, c_maxd), nevals);
    printf("   na jednostke t: %.1f enklozur, %.3f s CPU; zmiana arg po oknie: ", c_enc / (tb - ta), used / (tb - ta));
    arb_printn(dr, 12, 0); printf("\n   przyjete wg glebokosci (krok = chunk/2^d):");
    for (d = 0; d <= c_maxd; d++) if (c_hist[d]) printf(" d%d:%ld(log2 rel %.1f)", d, c_hist[d], c_rel_acc_sum[d] / c_hist[d]);
    printf("\n   podzialy wg glebokosci:");
    for (d = 0; d <= c_maxd; d++) if (c_hsplit[d]) printf(" d%d:%ld", d, c_hsplit[d]);
    printf("\n");
    fflush(stdout);
    arb_clear(dr); acb_clear(f0); acb_clear(f1);
}

/* tryb C: dolny/gorny bok poziomy t = t0, sigma od sigL do sigR jednym wywolaniem seg_arg (jak w rect_wind) */
static void
mode_C(double t0, double lim)
{
    arb_t dr; acb_t f0, f1; int ok, d;
    arb_init(dr); acb_init(f0); acb_init(f1);
    c_enc = c_acc = c_split = c_s0 = c_sang = c_sfa = 0; c_maxd = 0; c_abort = 0; c_lim = lim; c_t0 = cpu();
    for (d = 0; d < 64; d++) { c_hist[d] = c_hsplit[d] = 0; c_rel_acc_sum[d] = 0; c_rel_rej_min[d] = 1e300; }
    Zpt(f0, sigL, t0); Zpt(f1, sigR, t0);
    ok = seg_arg_i(dr, 1, t0, sigL, f0, sigR, f1, 0);
    printf("bok poziomy t=%g, sigma [%g,%g]: %s  CPU %.2f s  enklozur %ld (przyjete %ld, podzialow %ld: Z o 0 w kuli %ld), glebokosc max %d (krok min %.2e), zmiana arg ",
           t0, sigL, sigR, c_abort ? "PRZERWANE (limit CPU)" : (ok ? "ok" : "BLAD"), cpu() - c_t0, c_enc, c_acc, c_split, c_s0, c_maxd, 5.0 / pow(2.0, c_maxd));
    arb_printn(dr, 12, 0); printf("\n   przyjete wg glebokosci:");
    for (d = 0; d <= c_maxd; d++) if (c_hist[d]) printf(" d%d:%ld", d, c_hist[d]);
    printf("\n"); fflush(stdout);
    arb_clear(dr); acb_clear(f0); acb_clear(f1);
}

/* tryb D: jedna enklozura w kierunku poziomym (promien r w Re s) albo pionowym (dir = v) w punkcie (sig0, t0) */
static void
mode_D(double sig0, double t0, double r, int vert, int ordinary)
{
    acb_t s, f; double l2r, l2m, c0, c1; int h0;
    acb_init(s); acb_init(f);
    acb_set_d_d(s, sig0, t0);
    if (vert) mag_set_d(arb_radref(acb_imagref(s)), r); else mag_set_d(arb_radref(acb_realref(s)), r);
    c0 = cpu(); if (ordinary) zq_genus_jet(f, &Z, s, 1, prec); else zq_sur_jet(f, s, 1); c1 = cpu();
    ball_stats(f, &l2r, &l2m, &h0);
    printf("enklozura [%s] (%s) sigma0=%g t0=%g r=%g: CPU %.3f s, log2|mid|=%.1f, log2(rad/|mid|)=%.2f %s\n", ordinary ? "Z_Q zwykly" : "Z_sur", vert ? "pion" : "poziom", sig0, t0, r, c1 - c0, l2m, l2r - l2m, h0 ? "ZAWIERA 0" : "bez zera");
    fflush(stdout);
    acb_clear(s); acb_clear(f);
}

/* tryb E: rozbicie kosztu zq_sur_jet na prymitywy dla wejscia (sig0 +/- r) + i t0 (kierunek poziomy) */
static void
mode_E(double sig0, double t0, double r)
{
    int k; acb_t w, g, base; arb_t lb, e; acb_ptr a = _acb_vec_init(2), b = _acb_vec_init(2); double c0, c1;
    acb_init(w); acb_init(g); acb_init(base); arb_init(lb); arb_init(e);
    sqrtD_arb(lb, prec); arb_const_pi(e, prec); arb_mul_2exp_si(e, e, 1); arb_div(lb, lb, e, prec);
    for (k = 0; k < Z.npairs; k++)
    {
        double l2r, l2m; int h0;
        acb_set_d_d(w, sig0, t0 + tau[k]); mag_set_d(arb_radref(acb_realref(w)), r);
        c0 = cpu();
        if (Z.d1[k] == 1) acb_dirichlet_zeta_jet(a, w, 0, 1, prec); else acb_dirichlet_l_jet(a, w, Z.G1[k], Z.c1[k], 0, 1, prec);
        c1 = cpu(); ball_stats(a, &l2r, &l2m, &h0);
        printf("k=%d L1 (d1=%ld): CPU %.3f s, log2|mid|=%.1f log2rad=%.1f\n", k, Z.d1[k], c1 - c0, l2m, l2r); fflush(stdout);
        c0 = cpu(); acb_dirichlet_l_jet(b, w, Z.G2[k], Z.c2[k], 0, 1, prec); c1 = cpu(); ball_stats(b, &l2r, &l2m, &h0);
        printf("k=%d L2 (d2=%ld): CPU %.3f s, log2|mid|=%.1f log2rad=%.1f\n", k, Z.d2[k], c1 - c0, l2m, l2r); fflush(stdout);
        c0 = cpu(); acb_gamma(g, w, prec); c1 = cpu(); ball_stats(g, &l2r, &l2m, &h0);
        printf("k=%d Gamma: CPU %.3f s, log2|mid|=%.1f log2rad=%.1f\n", k, c1 - c0, l2m, l2r); fflush(stdout);
        c0 = cpu(); acb_set_arb(base, lb); acb_pow(base, base, w, prec); c1 = cpu();
        printf("k=%d pow: CPU %.3f s\n", k, c1 - c0); fflush(stdout);
    }
    acb_clear(w); acb_clear(g); acb_clear(base); arb_clear(lb); arb_clear(e); _acb_vec_clear(a, 2); _acb_vec_clear(b, 2);
}

/* tryb S: kontrola symetrii Z_sur(1 - conj s) = conj Z_sur(s) (lewy bok = sprzezony prawy) w kilku punktach */
static void
mode_S(void)
{
    double ts[6] = {0.05, 3.7, 50.3, 100.1, 300.9, 999.7}, sgs2[3] = {3.0, 1.2, 0.7}; int i, j;
    acb_t s1, s2, f1, f2, cf; arb_t d; mag_t m;
    acb_init(s1); acb_init(s2); acb_init(f1); acb_init(f2); acb_init(cf); arb_init(d); mag_init(m);
    for (j = 0; j < 3; j++)
        for (i = 0; i < 6; i++)
        {
            double l2r, l2d, l2z; int h0, hz;
            acb_set_d_d(s1, sgs2[j], ts[i]); acb_set_d_d(s2, 1.0 - sgs2[j], ts[i]);
            zq_sur_jet(f1, s1, 1); zq_sur_jet(f2, s2, 1); acb_conj(cf, f1);
            ball_stats(cf, &l2r, &l2z, &hz);                 /* log2|Z(s)| */
            acb_sub(f2, f2, cf, prec);                       /* Z(1 - conj s) - conj Z(s) */
            ball_stats(f2, &l2r, &l2d, &h0);
            printf("sigma=%.2f t=%7.2f: log2|Z(s)| = %9.1f; roznica Z(1-conj s) - conj Z(s): log2|srodek| = %9.1f, log2 promien = %9.1f -> %s\n", sgs2[j], ts[i], l2z, l2d, l2r, h0 ? "zawiera 0 (zgodne w granicach kuli)" : "NIEZGODNE");
        }
    acb_clear(s1); acb_clear(s2); acb_clear(f1); acb_clear(f2); acb_clear(cf); arb_clear(d); mag_clear(m);
}

/* tryb V: test zamkniecia certyfikatu w pasmie [ta,tb] po poprawce niedomiaru az (sur): kroki 6 i 7b na pasmie (jak "skan"), certyfikacja
 * znalezionych par, winding bloku rect_wind(ta,tb) i porownanie z N_on + N_off. Wypisuje tez wysokosci znalezionych par. */
static void
mode_V(double ta, double tb)
{
    double sa = ta - hstep, sb = tb + hstep, width; long W, nbad, i, nv = 0; int k; double t0v = cpu();
    Tmax = 1000.0;
    nbad = scan_line(sa, sb, hstep, 1);
    keep_on_in(ta, tb, 0);
    qsort(onz, non, sizeof(onzero_t), cmp_on);
    printf("krok 6 (pasmo [%g,%g]): %d zmian znaku, %ld prob nieokreslonych, CPU %.0f s\n", ta, tb, non, nbad, cpu() - t0v);
    for (k = 0; k < nsgs; k++) if (sgs[k] < sigR) nv += scan_vertical(sgs[k], sa, sb, 0.1);
    printf("krok 7b: kandydatow (par) lacznie %d (z tego z linii pionowych %ld), CPU %.0f s\n", noff, nv, cpu() - t0v);
    { double lo = 1e9, hi = 0; int in = 0; for (i = 0; i < noff; i++) if (offz[i].im >= ta && offz[i].im <= tb) { in++; if (offz[i].im < lo) lo = offz[i].im; if (offz[i].im > hi) hi = offz[i].im; }
      printf("   pary z Im w [%g,%g]: %d (najnizsza %.3f, najwyzsza %.3f)\n", ta, tb, in, lo, hi); fflush(stdout); }
    certify_all_part(1, 0);
    { long nc = 0; for (i = 0; i < noff; i++) nc += offz[i].cert + offz[i].mcert; printf("certyfikowane pudelka: %ld z %d par, CPU %.0f s\n", nc, noff, cpu() - t0v); fflush(stdout); }
    if (!rect_wind(&W, ta, tb, &width)) { printf("winding bloku NIEJEDNOZNACZNY (szer. %.3f)\n", width); return; }
    { long on = count_on_in(ta, tb), off = count_off_in(ta, tb);
      printf("BLOK [%g,%g]: W = %ld, na prostej %ld, poza (cert.) %ld, suma %ld -> %s; CPU %.0f s\n", ta, tb, W, on, off, on + off, (W == on + off) ? "ZGODNE (certyfikat bloku zamkniety)" : "NIEZGODNE", cpu() - t0v); }
    fflush(stdout);
}

int
main(int argc, char **argv)
{
    long D, seed; double sg;
    if (argc < 5) { fprintf(stderr, "uzycie: zq_sur_koszt D ziarno sigma A | B ta tb limitCPU\n"); return 1; }
    D = atol(argv[1]); seed = atol(argv[2]); sg = atof(argv[3]);
    init_sur(D, seed, sg);
    if (getenv("ORD")) { sur = 0; sfx[0] = 0; sigR = atof(getenv("ORD")); sigL = 1.0 - sigR; guard_on = 1; }   /* Z_Q zwykly tryb (sigR z kroku 1, np. 1.5), ze straznikiem */
    printf("# D=%ld h=%d ziarno=%ld tau =", D, Z.npairs, seed); { int k; for (k = 0; k < Z.npairs; k++) printf(" %.6f", tau[k]); } printf("\n");
    if (argv[4][0] == 'A') mode_A(sg);
    else if (argv[4][0] == 'B') mode_B(atof(argv[5]), atof(argv[6]), argc > 7 ? atof(argv[7]) : 120.0, argc > 8 ? atof(argv[8]) : 0.5);
    else if (argv[4][0] == 'D') mode_D(atof(argv[5]), atof(argv[6]), atof(argv[7]), argc > 8 && argv[8][0] == 'v', argc > 9 && argv[9][0] == 'o');
    else if (argv[4][0] == 'E') mode_E(atof(argv[5]), atof(argv[6]), atof(argv[7]));
    else if (argv[4][0] == 'S') mode_S();
    else if (argv[4][0] == 'V') mode_V(atof(argv[5]), atof(argv[6]));
    else if (argv[4][0] == 'C') mode_C(atof(argv[5]), argc > 6 ? atof(argv[6]) : 120.0);
    return 0;
}

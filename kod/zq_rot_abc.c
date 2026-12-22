/* zq_rot_abc.c: walidacja ewaluatora kod/zq_rot.h dla form (a,b,c) (20.10.2026 III; Z5 -> P8).
 * (A) (1,0,5) wobec sciezki diagonalnej lam2 = 5 (ta sama formula, inna enumeracja i ogon) i wobec kod/zq_genus.h (D = -20);
 * (B) (1,1,4), D = -15 (h = 2, jedna klasa na rodzaj) wobec kod/zq_genus.h - NIEZALEZNA metoda (iloczyny L Dirichleta);
 * (C) (1,1,6) wobec rownowaznej (1,3,8) (D = -23) - wartosci do porownania z PARI (kod/kontrola_abc_pari.gp);
 * (D) tozsamosci sum klas w Arb: D = -23: Z(1,1,6) + 2 Z(2,1,3) = 2 zeta L(chi_-23); D = -31: Z(1,1,8) + 2 Z(2,1,4);
 *     D = -59: Z(1,1,15) + 2 Z(3,1,5); D = -56: Z(1,0,14) + Z(2,0,7) + 2 Z(3,2,5) = 2 zeta L(chi_-56) oraz
 *     rodzaj glowny Z(1,0,14) + Z(2,0,7) = zeta L(chi_-56) + L(chi_8) L(chi_-7) (ZNANE: suma po klasach = w zeta_K);
 * (E) kule wejsciowe: (1,1,4) kula wobec genus -15 kula; (1,0,5) kula wobec diagonalnej kuli (promienie);
 * (F) koszt: (1,1,6) punkt i kula przy t = 400.
 * Uzycie: kod/zq_rot_abc [prec=64] [delta=0.1] [tmax=300]
 * Kompilacja (WSL, z katalogu glownego): gcc -O2 -w -I kod -o kod/zq_rot_abc kod/zq_rot_abc.c -lflint -lmpfr -lgmp -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "zq_genus.h"
#include "zq_rot.h"

static slong prec = 64; static double delta = 0.1;
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static long fail = 0;   /* licznik niepowodzen (kule sie nie przecinaja / wartosc poza kula); kod wyjscia main */
static double absdiff(const acb_t x, const acb_t y)
{   /* roznica SRODKOW kul (recenzja 20.10 III: acb_abs roznicy kul dawal ~0.7 (r_x + r_y), nie blad); brak przeciecia = niepowodzenie */
    acb_t mx, my, d; arb_t ab; double r; acb_init(mx); acb_init(my); acb_init(d); arb_init(ab);
    acb_get_mid(mx, x); acb_get_mid(my, y);
    acb_sub(d, mx, my, 4 * prec); acb_abs(ab, d, 4 * prec); r = arf_get_d(arb_midref(ab), ARF_RND_NEAR);
    if (!acb_overlaps(x, y)) { fail++; printf("  !!! KULE SIE NIE PRZECINAJA\n"); }
    acb_clear(mx); acb_clear(my); acb_clear(d); arb_clear(ab); return r;
}
static double rad(const acb_t x) { return fmax(mag_get_d(arb_radref(acb_realref(x))), mag_get_d(arb_radref(acb_imagref(x)))); }
static void pr(const char *nm, const acb_t x) { printf("  %-28s ", nm); acb_printn(x, 20, ARB_STR_NO_RADIUS); printf("  rad %.1e\n", rad(x)); }

/* L(s, chi_d) (Kronecker) w Arb; d = 1: zeta */
static void Lchi(acb_t res, long d, const acb_t s)
{
    if (d == 1) { acb_zeta(res, s, 2 * prec); return; }
    dirichlet_group_t G; dirichlet_char_t chi;
    dirichlet_group_init(G, (ulong) labs(d)); dirichlet_char_init(chi, G);
    if (!zq_kronecker_conrey(d, G, chi)) { printf("  brak charakteru dla d=%ld\n", d); acb_indeterminate(res); }
    else acb_dirichlet_l(res, s, G, chi, 2 * prec);   /* 2 prec (recenzja 20.10 III): strona L nie ogranicza testu */
    dirichlet_char_clear(chi); dirichlet_group_clear(G);
}
static void Zabc(acb_t res, long a, long b, long c, const acb_t s, double *sek)
{
    double t0 = now(); zq_rot_eval_abc(res, NULL, s, a, b, c, delta, prec); if (sek) *sek = now() - t0;
}

int main(int argc, char **argv)
{
    double tmax = argc > 3 ? atof(argv[3]) : 300.0, sek, sek2;
    double pts[7][2] = {{0.5, 10}, {0.5, 100}, {0.8, 100}, {1.5, 100}, {-0.5, 100}, {0.5, 300}, {2.0, 3}};
    zq_genus_t Z20, Z15; acb_t s, x, y, z, w, v; int k;
    if (argc > 1) prec = atol(argv[1]); if (argc > 2) delta = atof(argv[2]);
    acb_init(s); acb_init(x); acb_init(y); acb_init(z); acb_init(w); acb_init(v);
    printf("# zq_rot_abc: prec=%ld, delta=%g, FLINT %s\n", (long) prec, delta, FLINT_VERSION);
    printf("# roznice = |roznica SRODKOW kul| (od 20.10 III); kazda para kul sprawdzana na przeciecie (niepowodzenie -> FAIL na koncu)\n");
    zq_genus_init(&Z20, -20); zq_genus_init(&Z15, -15);
    printf("# (A) (1,0,5) [abc] vs lam2=5 [diag] vs genus D=-20;  (B) (1,1,4) [abc] vs genus D=-15\n");
    for (k = 0; k < 7; k++)
    {
        if (pts[k][1] > tmax) continue;
        acb_set_d_d(s, pts[k][0], pts[k][1]);
        printf("s = %.2f + %gi\n", pts[k][0], pts[k][1]);
        Zabc(x, 1, 0, 5, s, &sek); zq_rot_eval(y, NULL, s, 5.0, delta, prec); zq_genus_eval(z, &Z20, s, 2 * prec);
        pr("(1,0,5) abc", x); pr("lam2=5 diag", y);
        printf("  |abc-diag| = %.1e, |abc-genus| = %.1e (rad genus %.1e), czas abc %.2fs\n", absdiff(x, y), absdiff(x, z), rad(z), sek);
        Zabc(x, 1, 1, 4, s, &sek); zq_genus_eval(z, &Z15, s, 2 * prec);
        pr("(1,1,4) abc", x); pr("genus -15", z);
        printf("  |abc-genus| = %.1e, czas abc %.2fs\n", absdiff(x, z), sek);
        fflush(stdout);
    }
    printf("# (C) (1,1,6) vs rownowazna (1,3,8), D=-23 (PARI: kod/kontrola_abc_pari.gp)\n");
    for (k = 0; k < 7; k++)
    {
        if (pts[k][1] > tmax) continue;
        acb_set_d_d(s, pts[k][0], pts[k][1]);
        printf("s = %.2f + %gi\n", pts[k][0], pts[k][1]);
        Zabc(x, 1, 1, 6, s, &sek); Zabc(y, 1, 3, 8, s, &sek2);
        pr("(1,1,6)", x); pr("(1,3,8)", y);
        printf("  |roznica| = %.1e, czas %.2fs / %.2fs\n", absdiff(x, y), sek, sek2);
        fflush(stdout);
    }
    printf("# (D) tozsamosci sum klas (Arb: acb_dirichlet_l z charakterem Kroneckera)\n");
    for (k = 0; k < 7; k++)
    {
        if (pts[k][1] > tmax) continue;
        acb_set_d_d(s, pts[k][0], pts[k][1]);
        printf("s = %.2f + %gi\n", pts[k][0], pts[k][1]);
        /* -23 */
        Zabc(x, 1, 1, 6, s, NULL); Zabc(y, 2, 1, 3, s, NULL); acb_mul_2exp_si(y, y, 1); acb_add(x, x, y, prec);
        Lchi(z, 1, s); Lchi(w, -23, s); acb_mul(z, z, w, prec); acb_mul_2exp_si(z, z, 1);
        pr("Z(1,1,6)+2Z(2,1,3)", x); pr("2 zeta L(-23)", z); printf("  |roznica| = %.1e\n", absdiff(x, z));
        /* -31 */
        Zabc(x, 1, 1, 8, s, NULL); Zabc(y, 2, 1, 4, s, NULL); acb_mul_2exp_si(y, y, 1); acb_add(x, x, y, prec);
        Lchi(z, 1, s); Lchi(w, -31, s); acb_mul(z, z, w, prec); acb_mul_2exp_si(z, z, 1);
        pr("Z(1,1,8)+2Z(2,1,4)", x); pr("2 zeta L(-31)", z); printf("  |roznica| = %.1e\n", absdiff(x, z));
        /* -59 */
        Zabc(x, 1, 1, 15, s, NULL); Zabc(y, 3, 1, 5, s, NULL); acb_mul_2exp_si(y, y, 1); acb_add(x, x, y, prec);
        Lchi(z, 1, s); Lchi(w, -59, s); acb_mul(z, z, w, prec); acb_mul_2exp_si(z, z, 1);
        pr("Z(1,1,15)+2Z(3,1,5)", x); pr("2 zeta L(-59)", z); printf("  |roznica| = %.1e\n", absdiff(x, z));
        /* -56: wszystkie klasy i rodzaj glowny */
        Zabc(x, 1, 0, 14, s, NULL); Zabc(y, 2, 0, 7, s, NULL); acb_add(v, x, y, prec); Zabc(y, 3, 2, 5, s, NULL); acb_mul_2exp_si(y, y, 1); acb_add(x, v, y, prec);
        Lchi(z, 1, s); Lchi(w, -56, s); acb_mul(z, z, w, prec);
        acb_mul_2exp_si(y, z, 1);
        pr("Z(1,0,14)+Z(2,0,7)+2Z(3,2,5)", x); pr("2 zeta L(-56)", y); printf("  |roznica| = %.1e\n", absdiff(x, y));
        Lchi(w, 8, s); Lchi(y, -7, s); acb_mul(w, w, y, prec); acb_add(z, z, w, prec);
        pr("Z(1,0,14)+Z(2,0,7)", v); pr("zeta L(-56)+L(8)L(-7)", z); printf("  |roznica| = %.1e\n", absdiff(v, z));
        zq_rot_eval(y, NULL, s, 14.0, delta, prec); Zabc(x, 1, 0, 14, s, NULL);
        printf("  (1,0,14) abc vs lam2=14 diag: |roznica| = %.1e (rad %.1e / %.1e)\n", absdiff(x, y), rad(x), rad(y));
        fflush(stdout);
    }
    printf("# (E) kule wejsciowe (promienie enklozur)\n");
    {
        double ts[3] = {30, 100, 400}, rs[2] = {1e-3, 1e-4}; int i, j;
        for (i = 0; i < 3; i++) for (j = 0; j < 2; j++)
        {
            if (ts[i] > tmax) continue;
            acb_set_d_d(s, 0.8, ts[i]); mag_set_d(arb_radref(acb_imagref(s)), rs[j]);
            printf("s = 0.8 + i(%g +- %g):\n", ts[i], rs[j]);
            Zabc(x, 1, 1, 4, s, &sek); zq_genus_eval(z, &Z15, s, prec);
            printf("  (1,1,4) abc: |mid|=%.3e rad %.2e %s (%.1fs);  genus -15: |mid|=%.3e rad %.2e %s\n",
                   arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR), rad(x), acb_contains_zero(x) ? "ZAWIERA 0" : "bez 0", sek,
                   arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), rad(z), acb_contains_zero(z) ? "ZAWIERA 0" : "bez 0");
            acb_get_mid(w, s); Zabc(v, 1, 1, 4, w, NULL);          /* wartosc punktowa w srodku kuli */
            printf("  kontrola: kule abc/genus przecinaja sie: %s; wartosc w srodku lezy w kuli abc: %s, w kuli genus: %s\n",
                   acb_overlaps(x, z) ? "TAK" : "NIE", acb_contains(x, v) ? "TAK" : "NIE", acb_contains(z, v) ? "TAK" : "NIE");
            if (!acb_overlaps(x, z) || !acb_contains(x, v) || !acb_contains(z, v)) fail++;
            Zabc(x, 1, 0, 5, s, &sek); zq_rot_eval(y, NULL, s, 5.0, delta, prec); Zabc(v, 1, 0, 5, w, NULL);
            printf("  (1,0,5) abc: rad %.2e (%.1fs);  lam2=5 diag: rad %.2e;  roznica srodkow %.1e; przecinaja sie: %s; srodek w obu kulach: %s\n",
                   rad(x), sek, rad(y), absdiff(x, y), acb_overlaps(x, y) ? "TAK" : "NIE", (acb_contains(x, v) && acb_contains(y, v)) ? "TAK" : "NIE");
            if (!acb_contains(x, v) || !acb_contains(y, v)) fail++;
            fflush(stdout);
        }
    }
    printf("# (F) koszt (1,1,6), D=-23\n");
    {
        double ts[3] = {100, 400, 1000}; int i;
        for (i = 0; i < 3; i++)
        {
            if (ts[i] > fmax(tmax, 400)) continue;
            { long n0 = zq_rot_nterms; acb_set_d_d(s, 0.5, ts[i]); Zabc(x, 1, 1, 6, s, &sek); printf("  punkt t=%g: %.2fs, rad %.1e, gamm %ld (na te wartosc; recenzja 20.10: wczesniej licznik skumulowany)\n", ts[i], sek, rad(x), zq_rot_nterms - n0); }
            acb_set_d_d(s, 0.8, ts[i]); mag_set_d(arb_radref(acb_imagref(s)), 1e-3); Zabc(x, 1, 1, 6, s, &sek); printf("  kula t=%g r=1e-3: %.2fs, rad %.1e\n", ts[i], sek, rad(x));
            fflush(stdout);
        }
    }
    acb_clear(s); acb_clear(x); acb_clear(y); acb_clear(z); acb_clear(w); acb_clear(v);
    printf("# WYNIK TESTU: %s (niepowodzen: %ld)\n", fail ? "FAIL" : "PASS", fail);
    return fail ? 1 : 0;
}

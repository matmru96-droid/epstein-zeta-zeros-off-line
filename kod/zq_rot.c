/* zq_rot.c: test i koszt ewaluatora kod/zq_rot.h (obrocony kontur) - Z5, 19.10.2026.
 * (A) lam2 = 5 (D = -20): porownanie z kod/zq_genus.h (rozklad rodzajowy, niezalezna metoda) w kilku punktach;
 * (B) lam2 = sqrt(2) (forma niewymierna, P5): wartosc, promien kuli, czas, liczba niepelnych gamm.
 * Uzycie: kod/zq_rot [prec=64] [delta=0.1] [tmax=1000]
 * Kompilacja (WSL): gcc -O2 -w -o kod/zq_rot kod/zq_rot.c -lflint -lmpfr -lgmp -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "zq_genus.h"
#include "zq_rot.h"

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static void
punkt(const zq_genus_t *Z, double lam2, double sg, double t, double delta, slong prec)
{
    acb_t s, zg, zr, d; arb_t ab; double t0, dt; long n0 = zq_rot_nterms;
    acb_init(s); acb_init(zg); acb_init(zr); acb_init(d); arb_init(ab);
    acb_set_d_d(s, sg, t);
    t0 = now();
    if (!zq_rot_eval(zr, NULL, s, lam2, delta, prec)) { printf("  s=%g+%gi: zq_rot_eval nieudane\n", sg, t); return; }
    dt = now() - t0;
    printf("  s = %.2f + %gi: rot = ", sg, t); acb_printn(zr, 20, ARB_STR_NO_RADIUS); printf("  promien %.1e", mag_get_d(arb_radref(acb_realref(zr))));
    if (Z)
    {
        zq_genus_eval(zg, Z, s, 2 * prec);
        acb_sub(d, zr, zg, prec); acb_abs(ab, d, prec);
        printf("  |rot - genus| = %.1e (genus @%ld b: ", arf_get_d(arb_midref(ab), ARF_RND_NEAR), (long) (2 * prec)); acb_printn(zg, 20, 0); printf(")");
    }
    printf("  czas %.2fs, gamm %ld, dodatkowych prob %ld\n", dt, zq_rot_nterms - n0, zq_rot_nser); zq_rot_nser = 0;
    fflush(stdout);
    acb_clear(s); acb_clear(zg); acb_clear(zr); acb_clear(d); arb_clear(ab);
}

int main(int argc, char **argv)
{
    slong prec = argc > 1 ? atol(argv[1]) : 64; double delta = argc > 2 ? atof(argv[2]) : 0.1, tmax = argc > 3 ? atof(argv[3]) : 1000;
    zq_genus_t Z; double ts[5] = {10, 100, 300, 1000, 3000}; int k;
    printf("# zq_rot: prec=%ld, delta=%g (phi = pi/2 - delta), FLINT %s\n", (long) prec, delta, FLINT_VERSION);
    if (!zq_genus_init(&Z, -20)) return 1;
    printf("# (A) lam2 = 5, D = -20: rot vs genus\n");
    for (k = 0; k < 5 && ts[k] <= tmax; k++) punkt(&Z, 5.0, 0.5, ts[k], delta, prec);
    if (tmax >= 300) { punkt(&Z, 5.0, 0.8, 300, delta, prec); punkt(&Z, 5.0, 1.5, 300, delta, prec); punkt(&Z, 5.0, -0.5, 300, delta, prec); }
    printf("# (B) lam2 = sqrt(2) (P5): tylko rot\n");
    for (k = 1; k < 5 && ts[k] <= tmax; k++) punkt(NULL, sqrt(2.0), 0.5, ts[k], delta, prec);
    return 0;
}

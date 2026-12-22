/* 20.10.2026: promien enklozury Z_Q(s) dla KUL wejsciowych (boki pudelek w zq_cert): metoda rodzajowa (D=-20)
 * wobec zq_rot (lam2=5) przy delta = 0.1 i delta = 1/t. Kompilacja (WSL, z katalogu glownego projektu):
 *   gcc -O2 -w -I kod -o /tmp/test_ball kod/zq_rot_test_kule.c -lflint -lmpfr -lgmp -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "zq_genus.h"
#include "zq_rot.h"

static void opis(const char *nazwa, const acb_t f, double sek)
{
    double mr = arf_get_d(arb_midref(acb_realref(f)), ARF_RND_NEAR), mi = arf_get_d(arb_midref(acb_imagref(f)), ARF_RND_NEAR);
    double rr = mag_get_d(arb_radref(acb_realref(f))), ri = mag_get_d(arb_radref(acb_imagref(f)));
    double rad = fmax(rr, ri), am = hypot(mr, mi);
    printf("  %-16s |mid|=%.4e rad=%.3e  rad/|mid|=%.2e  %s  (%.2fs)\n", nazwa, am, rad, rad / am,
           acb_contains_zero(f) ? "ZAWIERA 0" : "bez 0", sek);
}

int main(int argc, char **argv)
{
    slong prec = 64; double ts[3] = {30, 100, 400}, rs[3] = {1e-2, 1e-3, 1e-4}; int i, j, k;
    double sigma = argc > 1 ? atof(argv[1]) : 0.8;
    zq_genus_t Z; acb_t s, f; clock_t c0;
    if (!zq_genus_init(&Z, -20)) return 1;
    acb_init(s); acb_init(f);
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
        {
            double t = ts[i], r = rs[j];
            printf("s = %g + i(%g +- %g):\n", sigma, t, r);
            acb_set_d_d(s, sigma, t); mag_set_d(arb_radref(acb_imagref(s)), r);
            c0 = clock(); zq_genus_eval(f, &Z, s, prec); opis("rodzajowa", f, (double) (clock() - c0) / CLOCKS_PER_SEC);
            for (k = 0; k < 2; k++)
            {
                double d = k ? 1.0 / t : 0.1; char nz[32]; sprintf(nz, "rot delta=%.4g", d);
                if (k == 0 && t >= 400) { printf("  %-16s pominieta (e^{delta t} = e^40)\n", nz); continue; }
                c0 = clock(); zq_rot_eval(f, NULL, s, 5.0, d, prec); opis(nz, f, (double) (clock() - c0) / CLOCKS_PER_SEC);
            }
            fflush(stdout);
        }
    acb_clear(s); acb_clear(f);
    return 0;
}

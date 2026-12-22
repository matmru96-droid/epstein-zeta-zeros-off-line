/*
 * zq_skladowe: składowe rodzajowe Z_Q na prostej krytycznej w postaci rzeczywistej (do P3, B §3).
 *
 * Z_Q(1/2+it) = (w/h) Σ_k L(s,χ_{d1,k}) L(s,χ_{d2,k}),  s = 1/2 + it  (rozkład rodzajowy, kod/zq_genus.h).
 * Postać rzeczywista: F_k(t) := Re[ e^{iϑ(t)} L(s,χ_{d1,k}) L(s,χ_{d2,k}) ],
 *   e^{iϑ(t)} = faza czynnika (√|D|/2π)^s Γ(s), tj. ϑ(t) = t log(√|D|/2π) + Im log Γ(1/2+it),
 * więc |F_k| = |L L| (bez zaniku e^{−πt/2}), a Σ_k F_k · (w/h) to funkcja typu Hardy'ego Z_Q^*(t)
 * (rzeczywista; część urojona wypisywana jako kontrola w ostatniej kolumnie: max |Im| po wszystkich k).
 *
 * Użycie: kod/zq_skladowe D t0 t1 krok [prec=64]  →  stdout: t F_1 ... F_h kontrola
 * Kompilacja (WSL): gcc -O2 -w -o kod/zq_skladowe kod/zq_skladowe.c -lflint -lmpfr -lgmp -lm
 * Status: NUMERYCZNE (double z kul Arb o promieniu < 1e-10; bez certyfikatu — wejście do statystyki P3).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "zq_genus.h"

int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "uzycie: zq_skladowe D t0 t1 krok [prec]\n"); return 1; }
    long D = atol(argv[1]);
    double t0 = atof(argv[2]), t1 = atof(argv[3]), hstep = atof(argv[4]);
    slong prec = argc > 5 ? atol(argv[5]) : 64;
    zq_genus_t Z;
    if (!zq_genus_init(&Z, D)) { fprintf(stderr, "zq_genus_init: D=%ld nieobslugiwane\n", D); return 1; }
    acb_t s, a, b, ph, lg, tmp;
    arb_t t, c;
    acb_init(s); acb_init(a); acb_init(b); acb_init(ph); acb_init(lg); acb_init(tmp);
    arb_init(t); arb_init(c);
    /* c = log(sqrt|D| / 2pi) */
    arb_set_si(c, -D); arb_sqrt(c, c, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_div(c, c, t, prec); arb_log(c, c, prec);
    long n = (long)floor((t1 - t0) / hstep + 0.5);
    printf("# D=%ld w=%d h=%d; kolumny: t", D, Z.w, Z.npairs);
    for (int k = 0; k < Z.npairs; k++) printf(" F[%ld,%ld]", Z.d1[k], Z.d2[k]);
    printf(" max|Im|\n");
    for (long i = 0; i <= n; i++)
    {
        double tt = t0 + i * hstep;
        arb_set_d(t, tt);
        acb_set_d_d(s, 0.5, tt);
        /* faza: exp(i (t c + Im lgamma(s))) */
        acb_lgamma(lg, s, prec);
        arb_mul(acb_realref(tmp), t, c, prec);
        arb_add(acb_realref(tmp), acb_realref(tmp), acb_imagref(lg), prec);
        arb_zero(acb_imagref(tmp));
        acb_mul_onei(tmp, tmp);
        acb_exp(ph, tmp, prec);
        printf("%.6f", tt);
        double worst = 0;
        for (int k = 0; k < Z.npairs; k++)
        {
            if (Z.d1[k] == 1) acb_dirichlet_zeta_jet(a, s, 0, 1, prec);
            else acb_dirichlet_l(a, s, Z.G1[k], Z.c1[k], prec);
            acb_dirichlet_l(b, s, Z.G2[k], Z.c2[k], prec);
            acb_mul(tmp, a, b, prec);
            acb_mul(tmp, tmp, ph, prec);
            double re = arf_get_d(arb_midref(acb_realref(tmp)), ARF_RND_NEAR);
            double im = fabs(arf_get_d(arb_midref(acb_imagref(tmp)), ARF_RND_NEAR));
            double rad = mag_get_d(arb_radref(acb_realref(tmp)));
            if (im > worst) worst = im;
            if (rad > worst) worst = rad;
            printf(" %.10e", re);
        }
        printf(" %.1e\n", worst);
    }
    acb_clear(s); acb_clear(a); acb_clear(b); acb_clear(ph); acb_clear(lg); acb_clear(tmp);
    arb_clear(t); arb_clear(c);
    return 0;
}

/* Walidacja kod/zq_genus.h wobec PARI lfunqf (wartosci z kod/kontrola_zq_pari.gp,
 * 14.10.2026, i z kod/kontrola_genus_pari.gp) i wobec kod/zq_epstein.h
 * (theta + niepelna gamma, trzecia reprezentacja).
 * Kompilacja (WSL): gcc -O2 -w -o zq_genus zq_genus.c -lflint -lmpfr -lgmp -lm
 */
#include "zq_genus.h"
#include "zq_epstein.h"

static void
test(long D, double lam2, double re, double im, const char *ref)
{
    zq_genus_t Z;
    acb_t s, r, r2;
    arb_t l2;
    acb_init(s); acb_init(r); acb_init(r2); arb_init(l2);
    if (!zq_genus_init(&Z, D)) { printf("D=%ld: init FAILED (niefundamentalny?)\n", D); return; }
    zq_genus_print(&Z);
    acb_set_d_d(s, re, im);
    zq_genus_eval(r, &Z, s, 128);
    printf("  Z_Q(%g+%gi) genus = ", re, im); acb_printn(r, 22, 0); printf("\n");
    printf("  PARI/ref:            %s\n", ref);
    arb_set_d(l2, lam2);
    if (im < 15) { zq_eval(r2, s, l2, 200); printf("  theta+gamma (zq_epstein.h): "); acb_printn(r2, 22, 0); printf("\n"); }
    acb_clear(s); acb_clear(r); acb_clear(r2); arb_clear(l2);
}

int main(void)
{
    test(-4, 1, 0.5, 0, "-3.9002649200019558828 (4 zeta(1/2) beta(1/2))");
    test(-4, 1, 2.0, 0, "6.0268120396919401235");
    test(-20, 5, 0.5, 10, "2.9511095555479667865 - 0.61400590309833294236 i");
    test(-24, 6, 0.5, 10, "1.5572295873718566592 - 3.1906057994221804830 i");
    test(-84, 21, 0.5, 10, "1.6734525068985375013 - 3.2666517024897624351 i");
    test(-20, 5, 0.932969697, 15.668249531, "~0 (zero Pottera-Titchmarsha, B par.1)");
    test(-8, 2, 0.5, 10, "(PARI: kontrola_genus_pari.gp)");
    test(-40, 10, 0.5, 10, "(PARI: kontrola_genus_pari.gp)");
    test(-840, 210, 0.5, 10, "(PARI: kontrola_genus_pari.gp)");
    {   /* czas przy t = 1000 */
        zq_genus_t Z; acb_t s, r; acb_init(s); acb_init(r);
        zq_genus_init(&Z, -20); acb_set_d_d(s, 0.5, 1000.0);
        zq_genus_eval(r, &Z, s, 64);
        printf("D=-20, Z_Q(1/2+1000i) prec 64: "); acb_printn(r, 15, 0); printf("\n");
        acb_clear(s); acb_clear(r);
    }
    return 0;
}

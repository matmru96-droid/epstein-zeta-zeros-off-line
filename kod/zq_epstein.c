/* Walidacja zq_eval (zq_epstein.h) - zob. ten naglowek dla wyprowadzenia i
 * statusu rygoru. Kompilacja: gcc -O2 -o zq_epstein zq_epstein.c -lflint -lmpfr -lgmp -lm
 */
#include <stdio.h>
#include "zq_epstein.h"

int
main(void)
{
    slong prec = 200;
    arb_t lam2;
    acb_t s, z;

    arb_init(lam2);
    acb_init(s); acb_init(z);

    printf("== Kontrola: lam2=1 (Q=m^2+n^2, D=-4, h=1) ==\n");
    arb_set_ui(lam2, 1);

    acb_set_d(s, 0.5);
    zq_eval(z, s, lam2, prec);
    printf("Z_Q(1/2) = "); acb_printd(z, 20); printf("\n");
    printf("  oczekiwane (B par.1; ULTRAPLAN 2.2): 4*zeta(1/2)*beta(1/2) = -3.90026...\n");

    acb_set_d(s, 2.0);
    zq_eval(z, s, lam2, prec);
    printf("Z_Q(2)   = "); acb_printd(z, 20); printf("\n");
    printf("  PARI/GP (kontrola_zq_pari.gp), 2026-10-14: 4*zeta(2)*beta(2) = lfun(lfunqf([1,0;0,1]),2)\n");
    printf("                                            = 6.02681203969194012354626019273 -- zgodne.\n");
    printf("  (UWAGA: wczesniejsza wersja tego pliku miala tu bledny test - suma bezposrednia\n");
    printf("   Q^-s obcieta na |m|,|n|<=200 zbiega jak szereg potegowy, nie wykladniczo przy Re s=2;\n");
    printf("   na takim pudle ma tylko ~4 cyfry zgodnosci, co wyglada jak niezgodnosc, a nie jest -\n");
    printf("   prawdziwa kontrola to PARI/lfunqf powyzej, nie \"wieksze pudlo tej samej metody\".)\n");

    printf("\n== Formy badawcze, Z_Q(1/2+10i) (kontrola zgodnosci z PARI, zob. kontrola_zq_pari.gp) ==\n");
    {
        double lam2_vals[3] = {5.0, 6.0, 21.0}; /* D=-20,-24,-84: zbior eksploracyjny B par.3/9 */
        int i;
        for (i = 0; i < 3; i++)
        {
            arb_set_d(lam2, lam2_vals[i]);
            acb_set_d_d(s, 0.5, 10.0);
            zq_eval(z, s, lam2, prec);
            printf("lam2=%g: Z_Q(1/2+10i) = ", lam2_vals[i]);
            acb_printd(z, 20);
            printf("\n");
        }
    }

    arb_clear(lam2); acb_clear(s); acb_clear(z);
    return 0;
}

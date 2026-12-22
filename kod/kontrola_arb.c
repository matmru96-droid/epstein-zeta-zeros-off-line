/* Kontrola Etap 0 (ULTRAPLAN.md §5/§6 Etap 0; B §4; .claude/rules/obliczenia.md).
 * Cel: odtworzenie pierwszych zer zeta(s) i L(s, chi_{-4}) (funkcja beta Dirichleta,
 * D = -4, h = 1) w Arb/FLINT, do porownania z kod/kontrola_pari.gp.
 *
 * zeta(s): acb_dirichlet_zeta_zeros - certyfikowane (metoda Turinga wbudowana w FLINT
 * dla samej funkcji zeta).
 * L(s,chi_-4): FLINT nie ma wbudowanego certyfikowanego izolatora zer dla ogolnych
 * L-funkcji Dirichleta (acb_dirichlet_isolate_hardy_z_zero i pokrewne sa specyficzne
 * dla zeta - sprawdzone w naglowku acb_dirichlet.h, 2026-10-14). To jest wlasnie
 * pytanie z B §4 ("czy lemat Turinga... przenosi sie na kombinacje L-funkcji") -
 * odpowiedz nalezy do Z1/Z3, nie do tej kontroli. Tu uzyta jest prosta bisekcja na
 * Hardy Z (acb_dirichlet_hardy_z) w oknach wyznaczonych przez zera z PARI/GP -
 * NIE jest to certyfikat "dokladnie jedno zero w prostokacie" z B §4, tylko kontrola
 * uruchomieniowa Etapu 0 (zgodnosc dwoch implementacji).
 *
 * Kompilacja: gcc -O2 -o kontrola_arb kontrola_arb.c -lflint -lmpfr -lgmp -lm
 * Srodowisko przy pierwszym uruchomieniu (2026-10-14, WSL Ubuntu 26.04 "resolute"):
 * libflint-dev 3.4.0-1 (apt, universe)
 */

#include <stdio.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/dirichlet.h>
#include <flint/acb_dirichlet.h>

static int
sign_at(const dirichlet_group_t G, const dirichlet_char_t chi, double x, slong prec)
{
    acb_t t, z;
    int s;
    acb_init(t);
    acb_init(z);
    acb_set_d(t, x);
    acb_dirichlet_hardy_z(z, t, G, chi, 1, prec);
    if (arb_is_negative(acb_realref(z)))
        s = -1;
    else if (arb_is_positive(acb_realref(z)))
        s = 1;
    else
        s = 0;
    acb_clear(t);
    acb_clear(z);
    return s;
}

static void
bisect(arb_t root, const dirichlet_group_t G, const dirichlet_char_t chi,
       double lo, double hi, slong prec)
{
    arb_t a, b, mid;
    acb_t t, z;
    int slo, i;

    arb_init(a);
    arb_init(b);
    arb_init(mid);
    acb_init(t);
    acb_init(z);

    arb_set_d(a, lo);
    arb_set_d(b, hi);
    slo = sign_at(G, chi, lo, prec);

    for (i = 0; i < 300; i++)
    {
        int smid;
        arb_add(mid, a, b, prec);
        arb_mul_2exp_si(mid, mid, -1);
        acb_set_arb(t, mid);
        acb_dirichlet_hardy_z(z, t, G, chi, 1, prec);
        if (arb_is_negative(acb_realref(z)))
            smid = -1;
        else if (arb_is_positive(acb_realref(z)))
            smid = 1;
        else
            break; /* kula zawiera 0: koniec precyzji dla tej bisekcji */

        if (smid == slo)
            arb_set(a, mid);
        else
            arb_set(b, mid);
    }
    arb_add(root, a, b, prec);
    arb_mul_2exp_si(root, root, -1);

    arb_clear(a);
    arb_clear(b);
    arb_clear(mid);
    acb_clear(t);
    acb_clear(z);
}

int
main(void)
{
    slong prec = 200;
    dirichlet_group_t G;
    dirichlet_char_t chi;
    fmpz_t n;
    acb_t zz;
    int i;
    /* pierwsze dziesiec zer L(s,chi_-4) z kod/kontrola_pari.gp (lfunzeros(lfuncreate(-4),30)) */
    double pari_zeros[10] = {
        6.0209489046975966549, 10.243770304166554552,
        12.988098012312422507, 16.342607104587222194,
        18.291993196123534838, 21.450611343983460497,
        23.278376520459531531, 25.728756425088727567,
        28.359634343025327785, 29.656384014593152721
    };

    dirichlet_group_init(G, 4);
    dirichlet_char_init(chi, G);
    dirichlet_char_first_primitive(chi, G);

    printf("Arb/FLINT: charakter mod 4, parzystosc (1 = nieparzysty, jak chi_-4): %d\n",
           dirichlet_parity_char(G, chi));

    printf("\n== zeta(s): zera, certyfikowane acb_dirichlet_zeta_zeros ==\n");
    fmpz_init(n);
    acb_init(zz);
    for (i = 1; i <= 3; i++)
    {
        fmpz_set_ui(n, i);
        acb_dirichlet_zeta_zeros(zz, n, 1, prec);
        printf("zero #%d: ", i);
        acb_printd(zz, 25);
        printf("\n");
    }

    printf("\n== L(s,chi_-4): bisekcja Hardy Z w oknach z PARI (NIE certyfikowane Turingiem) ==\n");
    for (i = 0; i < 10; i++)
    {
        arb_t root;
        arb_init(root);
        bisect(root, G, chi, pari_zeros[i] - 0.3, pari_zeros[i] + 0.3, prec);
        printf("zero #%d (PARI %.6f): Arb = ", i + 1, pari_zeros[i]);
        arb_printd(root, 25);
        printf("\n");
        arb_clear(root);
    }

    fmpz_clear(n);
    acb_clear(zz);
    dirichlet_char_clear(chi);
    dirichlet_group_clear(G);
    flint_cleanup();
    return 0;
}

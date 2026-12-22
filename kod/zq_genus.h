/* zq_genus.h - DRUGA, niezalezna implementacja Z_Q(s) (B par.4, Weryfikacja):
 * rozklad po charakterach rodzajow (B par.1: "chi rzeczywiste =>
 * L(s,chi) = L(s,chi_d1) L(s,chi_d2)"). Dla formy GLOWNEJ (m^2 + lam2 n^2,
 * klasa jednostkowa) dyskryminantu FUNDAMENTALNEGO D < 0 z JEDNA KLASA NA RODZAJ
 * (h = 2^(mu-1), mu = liczba dyskryminantow pierwszych w D):
 *
 *   Z_Q(s) = (w/h) * sum_{ {d1,d2}: d1*d2 = D, d1,d2 fundamentalne lub 1 }
 *                     L(s, chi_d1) * L(s, chi_d2),     L(s, chi_1) = zeta(s),
 *
 * w = liczba jednosci (4 dla D=-4, 6 dla D=-3, 2 poza tym). Wyprowadzenie:
 * Z_Q = w * zeta(s,[Q]) i zeta(s,C) = (1/h) sum_chi chi~(C) L(s,chi) (B par.1),
 * chi([Q]) = 1 dla klasy glownej; L(s,chi) dla charakteru rodzaju {d1,d2} to
 * L(s,chi_d1)L(s,chi_d2) (twierdzenie Kroneckera o charakterach rodzajow;
 * ZNANE, cytowane w B par.1 bez zrodla - SPRAWDZIC zrodlo przy Z1/Z8).
 * Zalozenie "jedna klasa na rodzaj" NIE jest sprawdzane w kodzie - kontrola
 * numeryczna wobec PARI lfunqf (kod/zq_genus.c) wykrywa jego naruszenie
 * (wtedy brakuje skladnikow z charakterami zespolonymi i wartosci sie roznia).
 *
 * Zalety wobec kod/zq_epstein.h (theta + niepelna gamma): brak utraty precyzji
 * z t (acb_dirichlet_l ma wlasne rygorystyczne oszacowania bledu; ~3 ms przy
 * t=10^3, ~20 ms przy 10^4, prec=64), dostep do skladowych L(s,chi) osobno
 * (potrzebne do P3 i modelu M2, B par.3/par.5). Wada: tylko D fundamentalne z
 * jedna klasa na rodzaj (zbior eksploracyjny i potwierdzajacy B par.9 spelniaja
 * to wg RAPORT1 5.2b; h = 3 z P8 - nie).
 *
 * Charaktery Kroneckera chi_d(n) = (d/n) jako charaktery Dirichleta mod |d|:
 * indeks Conreya znajdowany przez porownanie wartosci dla n = 1..|d|-1
 * (fmpz_kronecker), bez wzoru z pamieci.
 *
 * Status rygoru: arytmetyka kulowa (kazdy wynik to kula zawierajaca wartosc
 * dokladna, o ile wzor rozkladu jest poprawny dla danej formy - to jest
 * zalozenie matematyczne, nie numeryczne).
 */
#ifndef ZQ_GENUS_H
#define ZQ_GENUS_H

#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_dirichlet.h>
#include <flint/dirichlet.h>

#define ZQ_MAXP 16

typedef struct {
    long D;                 /* dyskryminant fundamentalny < 0 */
    int w;                  /* jednosci */
    int mu;                 /* liczba dyskryminantow pierwszych */
    long pd[ZQ_MAXP];       /* dyskryminanty pierwsze */
    int npairs;             /* 2^(mu-1) = h (zalozenie) */
    long d1[ZQ_MAXP], d2[ZQ_MAXP];
    dirichlet_group_t G1[ZQ_MAXP], G2[ZQ_MAXP];
    dirichlet_char_t c1[ZQ_MAXP], c2[ZQ_MAXP];
    int conrey1[ZQ_MAXP], conrey2[ZQ_MAXP];
} zq_genus_t;

/* indeks Conreya charakteru (d/.) mod |d|; d != 1. Zwraca 0 gdy nie znaleziono. */
static ulong
zq_kronecker_conrey(long d, dirichlet_group_t G, dirichlet_char_t chi)
{
    ulong q = (ulong) (d < 0 ? -d : d), m, n;
    fmpz_t a, b;
    fmpz_init(a); fmpz_init(b);
    for (m = 1; m < q; m++)
    {
        int ok = 1;
        if (n_gcd(m, q) != 1) continue;
        dirichlet_char_log(chi, G, m);
        for (n = 1; n < q; n++)
        {
            int v, k;
            ulong e;
            fmpz_set_si(a, d); fmpz_set_ui(b, n);
            k = fmpz_kronecker(a, b);
            e = dirichlet_chi(G, chi, n);
            if (e == DIRICHLET_CHI_NULL) v = 0;
            else if (e == 0) v = 1;
            else if (2 * e == G->expo) v = -1;
            else v = 99;
            if (v != k) { ok = 0; break; }
        }
        if (ok) { fmpz_clear(a); fmpz_clear(b); return m; }
    }
    fmpz_clear(a); fmpz_clear(b);
    return 0;
}

/* Rozklad D na dyskryminanty pierwsze; zwraca 0 gdy D nie jest fundamentalny. */
static int
zq_genus_init(zq_genus_t *Z, long D)
{
    long n = -D, n4, m, p, prod = 1;
    int i, k;
    if (D >= 0) return 0;
    Z->D = D; Z->mu = 0;
    Z->w = (D == -4) ? 4 : (D == -3) ? 6 : 2;
    if (n % 4 == 0)
    {
        n4 = n / 4;
        if (n4 % 2 == 1)
        {
            if (n4 % 4 == 1) Z->pd[Z->mu++] = -4;  /* D/4 = -n4 = 3 mod 4 */
            else return 0;                          /* D/4 = 1 mod 4: niefundamentalny */
            m = n4;
        }
        else
        {
            if (n4 % 4 != 2) return 0;              /* 8 | n4: niefundamentalny */
            m = n4 / 2;                             /* nieparzyste */
            /* D/4 = -2m mod 8: m=1 mod 4 -> 6 mod 8 -> -8; m=3 mod 4 -> 2 mod 8 -> 8 */
            Z->pd[Z->mu++] = (m % 4 == 1) ? -8 : 8;
        }
    }
    else
    {
        if (n % 4 != 3) return 0;                   /* D = 1 mod 4 wymagane */
        m = n;
    }
    for (p = 3; p <= m; p += 2)
    {
        if (m % p == 0)
        {
            if ((m / p) % p == 0) return 0;         /* kwadrat: niefundamentalny */
            if (Z->mu >= ZQ_MAXP) return 0;
            Z->pd[Z->mu++] = (p % 4 == 1) ? p : -p;
            m /= p;
        }
    }
    for (i = 0; i < Z->mu; i++) prod *= Z->pd[i];
    if (prod != D) return 0;
    /* pary {d1,d2}: podzbiory bez elementu 0 */
    Z->npairs = 1 << (Z->mu - 1);
    for (k = 0; k < Z->npairs; k++)
    {
        long dd = 1;
        for (i = 1; i < Z->mu; i++)
            if (k & (1 << (i - 1))) dd *= Z->pd[i];
        Z->d1[k] = dd; Z->d2[k] = D / dd;
        if (Z->d1[k] != 1)
        {
            dirichlet_group_init(Z->G1[k], (ulong) labs(Z->d1[k]));
            dirichlet_char_init(Z->c1[k], Z->G1[k]);
            Z->conrey1[k] = (int) zq_kronecker_conrey(Z->d1[k], Z->G1[k], Z->c1[k]);
            if (Z->conrey1[k] == 0) return 0;
        }
        dirichlet_group_init(Z->G2[k], (ulong) labs(Z->d2[k]));
        dirichlet_char_init(Z->c2[k], Z->G2[k]);
        Z->conrey2[k] = (int) zq_kronecker_conrey(Z->d2[k], Z->G2[k], Z->c2[k]);
        if (Z->conrey2[k] == 0) return 0;
    }
    return 1;
}

static void
zq_genus_print(const zq_genus_t *Z)
{
    int k;
    printf("D=%ld: w=%d, mu=%d, h(zalozone)=%d, pary: ", Z->D, Z->w, Z->mu, Z->npairs);
    for (k = 0; k < Z->npairs; k++)
        printf("{%ld,%ld}(Conrey %d,%d) ", Z->d1[k], Z->d2[k], Z->conrey1[k], Z->conrey2[k]);
    printf("\n");
}

/* Z_Q(s) i (opcjonalnie) pochodna: res[0] = Z_Q, res[1] = Z_Q' gdy len = 2 */
static void
zq_genus_jet(acb_ptr res, const zq_genus_t *Z, const acb_t s, slong len, slong prec)
{
    acb_ptr a = _acb_vec_init(2), b = _acb_vec_init(2);
    acb_t tmp;
    int k;
    acb_init(tmp);
    _acb_vec_zero(res, len);
    for (k = 0; k < Z->npairs; k++)
    {
        if (Z->d1[k] == 1) acb_dirichlet_zeta_jet(a, s, 0, len, prec);
        else acb_dirichlet_l_jet(a, s, Z->G1[k], Z->c1[k], 0, len, prec);
        acb_dirichlet_l_jet(b, s, Z->G2[k], Z->c2[k], 0, len, prec);
        acb_mul(tmp, a, b, prec);
        acb_add(res, res, tmp, prec);
        if (len == 2)
        {
            acb_mul(tmp, a + 1, b, prec);
            acb_add(res + 1, res + 1, tmp, prec);
            acb_mul(tmp, a, b + 1, prec);
            acb_add(res + 1, res + 1, tmp, prec);
        }
    }
    acb_mul_si(res, res, Z->w, prec);
    acb_div_si(res, res, Z->npairs, prec);
    if (len == 2)
    {
        acb_mul_si(res + 1, res + 1, Z->w, prec);
        acb_div_si(res + 1, res + 1, Z->npairs, prec);
    }
    _acb_vec_clear(a, 2); _acb_vec_clear(b, 2);
    acb_clear(tmp);
}

static void
zq_genus_eval(acb_t res, const zq_genus_t *Z, const acb_t s, slong prec)
{
    zq_genus_jet(res, Z, s, 1, prec);
}

/* Lambda_Q(s) = (sqrt|D|/2pi)^s Gamma(s) Z_Q(s); rzeczywista na Re s = 1/2. */
static void
zq_genus_lambda(acb_t res, const zq_genus_t *Z, const acb_t s, slong prec)
{
    acb_t z, g, base;
    arb_t c, twopi;
    acb_init(z); acb_init(g); acb_init(base); arb_init(c); arb_init(twopi);
    zq_genus_eval(z, Z, s, prec);
    acb_gamma(g, s, prec);
    arb_set_si(c, -Z->D); arb_sqrt(c, c, prec);
    arb_const_pi(twopi, prec);
    arb_mul_2exp_si(twopi, twopi, 1);
    arb_div(c, c, twopi, prec);
    acb_set_arb(base, c);
    acb_pow(base, base, s, prec);
    acb_mul(res, base, g, prec);
    acb_mul(res, res, z, prec);
    acb_clear(z); acb_clear(g); acb_clear(base); arb_clear(c); arb_clear(twopi);
}

#endif

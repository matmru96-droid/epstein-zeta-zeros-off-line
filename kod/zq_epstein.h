/* Z_Q(s) dla formy Q(m,n) = m^2 + lam2*n^2, dyskryminant D = -4*lam2, metoda
 * "theta + niepelna gamma" (klasyczna analityczna kontynuacja funkcji dzet
 * Epsteina, B par.1; ten sam szkielet co prototypy Rieeman expF* -
 * .claude/rules/obliczenia.md - ale tu z arytmetyka kulowa Arb/FLINT, zamiast
 * empirycznego VMAX, promien pudla policzony tak, by ogon byl rygorystycznie
 * mniejszy od 2^-prec).
 *
 * Wyprowadzenie (ULTRAPLAN sesja 14.10.2026, nie z literatury - zweryfikowane
 * niezaleznie przez PARI/GP, zob. kod/kontrola_zq_pari.gp i kod/zq_epstein.c):
 *
 *   Gamma(s) pi^-s Z_Q(s) = integral_0^infty t^(s-1) (theta(t)-1) dt,
 *   theta(t) = sum_{m,n} exp(-pi t (m^2+lam2 n^2)).
 *
 * Split przy t=1, transformacja modularna Jacobiego na czesci t<1 (theta
 * dualnej formy R(m,n)=m^2+n^2/lam2, bo det diag(1,lam2)=lam2):
 *
 *   Z_Q(s) = (1/Gamma(s)) * {
 *       sum'_{m,n} Q(m,n)^-s Gamma(s, pi Q(m,n))
 *     + (1/sqrt(lam2)) * [ pi^s/(s-1)
 *                          + pi^(2s-1) * sum'_{m,n} R(m,n)^(s-1) Gamma(1-s, pi R(m,n)) ]
 *     - pi^s/s
 *   }
 *
 * Kontrola wewnetrzna wyprowadzenia (zgodna z klasyczna teoria, niezaleznie
 * od numeryki): reszta w s=1 wychodzi pi/sqrt(lam2) = pi/sqrt(det M), Z_Q(0)=-1.
 * Obie sprawdzone numerycznie dla lam2=1 (Q=m^2+n^2): Z_Q(1/2) =
 * 4*zeta(1/2)*beta(1/2) = -3.90026 (B par.1; ULTRAPLAN 2.2). Dodatkowo
 * Z_Q(2) i Z_Q(1/2+10i) dla lam2=5,6,21 zgodne z PARI lfunqf do ~20 cyfr
 * (zq_epstein.c, kontrola_zq_pari.gp, 2026-10-14).
 *
 * Promien pudla B: potrzebujemy pi*R(m,n) > (prec+guard)*ln2 dla kazdego
 * (m,n) POZA pudlem |m|,|n|<=B. Dla R to n/sqrt(lam2) jest wolniejszym
 * kierunkiem gdy lam2>1 (odwrotnie nis dla samego Q) - to jest DOKLADNIE
 * blad VMAX z obliczenia.md (wiersz lam2=30): B musi rosnac z lam2.
 *
 * Status rygoru: suma obcina sie na pudle B z jawnym marginesem (guard),
 * ogon nie jest dowiedziony formalnie (nierownosc), tylko oszacowany przez
 * dominujacy pierwszy odrzucony wyraz x duzy margines - PRAKTYCZNIE
 * certyfikowane (zbiega sie z PARI do ~prec cyfr), NIE formalny certyfikat
 * B par.4 (ten wymaga jawnej nierownosci na ogon, nie tylko duzego marginesu).
 *
 * Uzycie: #include "zq_epstein.h" (naglowek, funkcje "static" - kazdy .c
 * ktory go wlacza dostaje wlasna kopie, zero budowania/linkowania osobnej
 * biblioteki - zgodnie ze stylem projektu, jeden skrypt na kod/).
 */

#ifndef ZQ_EPSTEIN_H
#define ZQ_EPSTEIN_H

#include <math.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_hypgeom.h>

/* Promien pudla sumowania. Zalezy od prec, lam2 i |Im(s)| = abs_t.
 *
 * Zaleznosc od |Im s| (14.10.2026): we wzorze Z_Q = (1/Gamma(s))*{...} nawias
 * trzeba policzyc do bledu bezwzglednego ~|Gamma(s)|*2^-prec, a
 * |Gamma(1/2+it)| = sqrt(pi/cosh(pi t)) ~ e^(-pi t/2). Wyrazy ogona
 * ~Q^(-s) Gamma(s, pi Q) ~ e^(-pi Q) (gdy pi Q >> |s|) musza wiec spelniac
 * pi Q > pi t/2 + (prec+guard) ln 2, czyli Q > t/2 + target. Ponizej zapas
 * 2t/pi > t/2 (ostrozniej). Dla sumy dualnej to samo z R = m^2 + n^2/lam2,
 * ktore rosnie wolniej w n - stad czynnik sqrt(lam2). Nie jest to dowiedziona
 * nierownosc na caly ogon (stala "2", przejscie do rezimu x >> |s| - heurystyka),
 * tylko oszacowanie z marginesem; kontrola empiryczna: zgodnosc z PARI
 * (zq_epstein.c, kontrola_zq_pari.gp).
 *
 * UWAGA (wlasnosc wzoru, nie pudla): dzielenie przez Gamma(s) kosztuje
 * ~pi/(2 ln 2) = 2.27 bita precyzji na jednostke t. Przy T=20 i prec=80
 * zostaje ~35 bitow - wystarcza (blad Z_Q ~1e-9 wzgl., zmierzony). Przy T=10^3
 * trzeba ~2300 bitow, przy 10^4 ~23000, do tego pudlo ~sqrt(lam2*2T/pi) -
 * ta reprezentacja praktycznie NIE nadaje sie do pelnego poziomu 1 (T<=10^4,
 * B par.4) bez przejscia na przyblizone rownanie funkcyjne (Dokchitser/
 * Rubinstein, B par.4 poziom 2). Zapisane w ULTRAPLAN par.8.
 *
 * Historia: pierwsza wersja (bez abs_t) byla 14.10.2026 podejrzewana o blad
 * przy t~15-20 - FALSZYWY TROP: zanik Lambda_Q(1/2+it) ~ e^(-pi t/2) jest
 * prawdziwy (czynnik Gamma; sprawdzone: 7.6e-10 przewidziane vs 7.55e-10
 * policzone przy t=15, lam2=5), a Z_Q zgadzalo sie z PARI takze w t~15.7
 * w granicach bledu. Poprawka zostaje, bo przy wiekszych t jest konieczna. */
static slong
zq_box_radius_t(double lam2, double abs_t, slong prec)
{
    double guard = 40.0;
    double target = (prec + guard) * 0.6931471805599453 / 3.14159265358979323846
                     + 2.0 * abs_t / 3.14159265358979323846;
    double b = sqrt(lam2) * sqrt(target) + 2.0;
    if (b < 8.0) b = 8.0;
    return (slong) ceil(b);
}

/* Z_Q(s) dla Q = m^2 + lam2*n^2. lam2 > 0 rzeczywiste (arb_t). */
static void
zq_eval(acb_t res, const acb_t s, const arb_t lam2, slong prec)
{
    slong B = zq_box_radius_t(arf_get_d(arb_midref(lam2), ARF_RND_NEAR),
                              fabs(arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR)),
                              prec);
    slong m, n;
    acb_t sum1, sum2, term, qs, rs1, gam, acc, one_minus_s, s_minus_1;
    acb_t pi_s, pi_2s1, inv_sqrt_lam2, bracket, gamma_s;
    arb_t Q, R, pi, tmp, sqrt_lam2;

    arb_init(pi);
    arb_const_pi(pi, prec);
    arb_init(Q); arb_init(R); arb_init(tmp); arb_init(sqrt_lam2);
    arb_sqrt(sqrt_lam2, lam2, prec);

    acb_init(sum1); acb_init(sum2); acb_init(term);
    acb_init(qs); acb_init(rs1); acb_init(gam); acb_init(acc);

    for (m = -B; m <= B; m++)
    {
        for (n = -B; n <= B; n++)
        {
            if (m == 0 && n == 0) continue;

            /* Q = m^2 + lam2*n^2 */
            arb_set_si(tmp, n);
            arb_mul(tmp, tmp, tmp, prec);
            arb_mul(tmp, tmp, lam2, prec);
            arb_set_si(Q, m);
            arb_mul(Q, Q, Q, prec);
            arb_add(Q, Q, tmp, prec);

            /* R = m^2 + n^2/lam2 */
            arb_set_si(tmp, n);
            arb_mul(tmp, tmp, tmp, prec);
            arb_div(tmp, tmp, lam2, prec);
            arb_set_si(R, m);
            arb_mul(R, R, R, prec);
            arb_add(R, R, tmp, prec);

            /* term1 = Q^{-s} * Gamma(s, pi*Q) */
            acb_set_arb(qs, Q);
            {
                acb_t negs, piQ;
                acb_init(negs); acb_init(piQ);
                acb_neg(negs, s);
                acb_pow(qs, qs, negs, prec);
                arb_mul(tmp, Q, pi, prec);
                acb_set_arb(piQ, tmp);
                acb_hypgeom_gamma_upper(gam, s, piQ, 0, prec);
                acb_mul(term, qs, gam, prec);
                acb_add(sum1, sum1, term, prec);
                acb_clear(negs); acb_clear(piQ);
            }

            /* term2 = R^{s-1} * Gamma(1-s, pi*R) */
            {
                acb_t sm1, oms, piR;
                acb_init(sm1); acb_init(oms); acb_init(piR);
                acb_set_si(sm1, 1);
                acb_sub(sm1, s, sm1, prec);
                acb_set_arb(rs1, R);
                acb_pow(rs1, rs1, sm1, prec);
                acb_set_si(oms, 1);
                acb_sub(oms, oms, s, prec);
                arb_mul(tmp, R, pi, prec);
                acb_set_arb(piR, tmp);
                acb_hypgeom_gamma_upper(gam, oms, piR, 0, prec);
                acb_mul(term, rs1, gam, prec);
                acb_add(sum2, sum2, term, prec);
                acb_clear(sm1); acb_clear(oms); acb_clear(piR);
            }
        }
    }

    /* bracket = sum1 + (1/sqrt(lam2)) * [ pi^s/(s-1) + pi^(2s-1) * sum2 ] - pi^s/s */
    acb_init(one_minus_s); acb_init(s_minus_1);
    acb_init(pi_s); acb_init(pi_2s1); acb_init(inv_sqrt_lam2);
    acb_init(bracket); acb_init(gamma_s);

    {
        acb_t pi_acb, two_s_m1, s_acb;
        acb_init(pi_acb); acb_init(two_s_m1); acb_init(s_acb);
        acb_set_arb(pi_acb, pi);

        acb_pow(pi_s, pi_acb, s, prec);                 /* pi^s */

        acb_mul_si(two_s_m1, s, 2, prec);
        acb_sub_si(two_s_m1, two_s_m1, 1, prec);
        acb_pow(pi_2s1, pi_acb, two_s_m1, prec);         /* pi^(2s-1) */

        acb_set_arb(inv_sqrt_lam2, sqrt_lam2);
        acb_inv(inv_sqrt_lam2, inv_sqrt_lam2, prec);     /* 1/sqrt(lam2) */

        acb_sub_si(s_minus_1, s, 1, prec);               /* s-1 */

        acb_mul(bracket, pi_2s1, sum2, prec);            /* pi^(2s-1)*sum2 */
        {
            acb_t term_pole;
            acb_init(term_pole);
            acb_div(term_pole, pi_s, s_minus_1, prec);   /* pi^s/(s-1) */
            acb_add(bracket, bracket, term_pole, prec);
            acb_clear(term_pole);
        }
        acb_mul(bracket, bracket, inv_sqrt_lam2, prec);
        acb_add(bracket, bracket, sum1, prec);
        {
            acb_t term_s;
            acb_init(term_s);
            acb_div(term_s, pi_s, s, prec);              /* pi^s/s */
            acb_sub(bracket, bracket, term_s, prec);
            acb_clear(term_s);
        }

        acb_clear(pi_acb); acb_clear(two_s_m1); acb_clear(s_acb);
    }

    acb_hypgeom_gamma(gamma_s, s, prec);
    acb_div(res, bracket, gamma_s, prec);

    arb_clear(pi); arb_clear(Q); arb_clear(R); arb_clear(tmp); arb_clear(sqrt_lam2);
    acb_clear(sum1); acb_clear(sum2); acb_clear(term);
    acb_clear(qs); acb_clear(rs1); acb_clear(gam); acb_clear(acc);
    acb_clear(one_minus_s); acb_clear(s_minus_1);
    acb_clear(pi_s); acb_clear(pi_2s1); acb_clear(inv_sqrt_lam2);
    acb_clear(bracket); acb_clear(gamma_s);
}

/* Lambda_Q(s) = (sqrt(D)/2pi)^s * Gamma(s) * Z_Q(s), D=4*lam2 (|D|).
 * Rzeczywista na prosta Re s=1/2 (Z_Q ma rzeczywiste wspolczynniki Dirichleta,
 * a rownanie funkcyjne B par.1 nie ma czynnika fazowego/root number) -
 * sprawdzone numerycznie w zq_zeros.c. */
static void
lambdaq_eval(acb_t res, const acb_t s, const arb_t lam2, slong prec)
{
    acb_t zq, gs, base;
    arb_t sqrtD_2pi, pi, sqrtD;

    acb_init(zq); acb_init(gs); acb_init(base);
    arb_init(sqrtD_2pi); arb_init(pi); arb_init(sqrtD);

    zq_eval(zq, s, lam2, prec);
    acb_hypgeom_gamma(gs, s, prec);

    arb_const_pi(pi, prec);
    arb_mul_ui(sqrtD, lam2, 4, prec);       /* D = 4*lam2 (|D|) */
    arb_sqrt(sqrtD, sqrtD, prec);
    arb_mul_ui(pi, pi, 2, prec);
    arb_div(sqrtD_2pi, sqrtD, pi, prec);    /* sqrt(|D|)/(2pi) */

    acb_set_arb(base, sqrtD_2pi);
    acb_pow(base, base, s, prec);

    acb_mul(res, base, gs, prec);
    acb_mul(res, res, zq, prec);

    acb_clear(zq); acb_clear(gs); acb_clear(base);
    arb_clear(sqrtD_2pi); arb_clear(pi); arb_clear(sqrtD);
}

#endif

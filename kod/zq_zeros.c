/* Z3 (poziom 1), pierwszy przebieg: zliczanie zer Z_Q(s) dla zbioru
 * eksploracyjnego (B par.3/par.9: D=-20,-24,-84, czyli lam2=5,6,21).
 *
 * Konwencja zliczania (jawna, bo pliki zrodlowe w prototypach uzywaly roznych -
 * CLAUDE.md "Zasady badan"; ULTRAPLAN 2.5 pkt 6):
 *   - N_on(T)  = #{zera na prostej Re s=1/2, 0<Im s<=T} - przez zmiany znaku
 *     funkcji Hardy'ego Z_Q^*(t) := Lambda_Q(1/2+it) (rzeczywista - zob.
 *     uwaga nizej i kontrola w main()).
 *   - N_tot(T) = #{zera w prostokacie SIGMA_L<Re s<SIGMA_R, 0<Im s<=T} przez
 *     zasade argumentu na Lambda_Q (te same zera co Z_Q dla Im s>0: Gamma(s)
 *     i (sqrt|D|/2pi)^s nie maja zer; bieguny Gamma w s=0,-1,-2,... kasuja sie
 *     z trywialnymi zerami Z_Q, wiec Lambda_Q jest regularna na Re s=SIGMA_L=-2;
 *     jedyne bieguny Lambda_Q to s=0 i s=1 - oba na Im s=0, czyli POD dolnym
 *     brzegiem t=DELTA, ale w odleglosci tylko DELTA od niego: tam argument
 *     zmienia sie szybko i to jest kandydat na zrodlo bledu unwrap).
 *   BLAD (znaleziony 14.10.2026, przyczyna ustalona tego samego dnia): pierwszy
 *   przebieg (T=20) dal dla lam2=5 N_tot=10 przy N_on=10, a para zer poza prosta
 *   przy t~15.668 (Re s~0.933 i ~0.067; Potter-Titchmarsh / McPhedran /
 *   Bombieri-Ghosh) lezy W prostokacie - niezalezny winding w PARI/GP na tym
 *   samym konturze (kod/kontrola_winding_pari.gp) daje 12. Przyczyna: argument
 *   byl brany jako SRODEK kuli acb_arg(Lambda_Q). Na Re s=1/2 Lambda_Q jest
 *   rzeczywista; gdy Re<0, a |Im| jest ponizej promienia kuli (~1e-22), kula
 *   przecina ujemna os rzeczywista i acb_arg zwraca pelny przedzial [-pi,pi]
 *   ze srodkiem 0 - zamiast +-pi. Probka dokladnie w sigma=1/2 (parzyste nsamp)
 *   na dolnym i gornym brzegu dawala wiec skok ~pi zamiast ~0, czyli -1 obrot
 *   na brzeg, lacznie -2 - NIEZALEZNIE od rozdzielczosci (do 1200 probek/brzeg
 *   ten sam wynik), stad kontrola podwojenia nic nie wykryla. Sygnatura:
 *   max|delta arg| ~ 3.08-3.13 ~ pi (PARI na tym samym konturze: 0.65). Male
 *   pudelko wokol zera NA prostej (t~1.45) dawalo z tego samego powodu 0 zamiast
 *   1 (scratch diag4.c). Ewaluator Z_Q jest w porzadku (zgodny z PARI takze na
 *   brzegach Re s=-2, 3). Poprawka: atan2 ze srodkow Re/Im kuli + test
 *   acb_contains_zero (arg_sample). Pomiar max|delta arg| zostaje jako
 *   sygnatura tego typu bledu. Wniosek: "ta sama liczba przy podwojeniu
 *   rozdzielczosci" NIE jest kontrola - konieczna druga implementacja (PARI).
 *   - N_off(T) = N_tot(T) - N_on(T): zera z Re s != 1/2 w tym samym prostokacie.
 *   - Para zespolona rho, rho~ (sprzezenie) liczona jako DWA zera (jak RAPORT1
 *     5.2, nie jak expI - obliczenia.md).
 *   - SIGMA_L=-2, SIGMA_R=3: pasmo szersze niz [0,1], by zlapac ewentualne
 *     zera Re s>1 albo Re s<0 typu Davenporta-Heilbronna (B par.1) - ale NIE
 *     dowiedzione, ze poza tym pasmem nie ma dalszych; to jest ograniczenie
 *     tego przebiegu, nie twierdzenie.
 *
 * Status rygoru: zasada argumentu przez probkowanie z kontrola podwojenia
 * rozdzielczosci (ten sam calkowity wynik przy N i 2N probek na brzeg) -
 * PRAKTYCZNA pewnosc, NIE formalny certyfikat "dokladnie jedno zero w
 * prostokacie" z B par.4 (ten wymaga dowiedzionej gornej granicy na krok
 * zmiany argumentu, nie tylko sprawdzenia empirycznego). Zera na prostej:
 * zmiana znaku na gridzie o kroku STEP, bez podzialu dalej (sama LOKALIZACJA
 * zera nie jest tu celem - cel to policzenie N_on(T), do czego wystarcza
 * wykrycie kazdej zmiany znaku).
 *
 * Kompilacja: gcc -O2 -o zq_zeros zq_zeros.c -lflint -lmpfr -lgmp -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "zq_epstein.h"

#define SIGMA_L (-2.0)
#define SIGMA_R (3.0)
#define DELTA (0.05)   /* dolny brzeg prostokata, > 0 by ominac biegun w s=0 */

static double
hardy_sample(const arb_t lam2, double t, slong prec, double *im_check)
{
    acb_t s, lam;
    double re;
    acb_init(s); acb_init(lam);
    acb_set_d_d(s, 0.5, t);
    lambdaq_eval(lam, s, lam2, prec);
    re = arf_get_d(arb_midref(acb_realref(lam)), ARF_RND_NEAR);
    if (im_check)
        *im_check = arf_get_d(arb_midref(acb_imagref(lam)), ARF_RND_NEAR);
    acb_clear(s); acb_clear(lam);
    return re;
}

/* N_on(T): zmiany znaku Re(Lambda_Q(1/2+it)) na gridzie (0,T], krok STEP. */
static slong
count_online(const arb_t lam2, double T, double step, slong prec, double *max_im_seen)
{
    double t, prev, im;
    slong count = 0;
    prev = hardy_sample(lam2, step, prec, &im);
    if (fabs(im) > *max_im_seen) *max_im_seen = fabs(im);
    for (t = 2 * step; t <= T + 1e-9; t += step)
    {
        double cur = hardy_sample(lam2, t, prec, &im);
        if (fabs(im) > *max_im_seen) *max_im_seen = fabs(im);
        if ((prev < 0 && cur > 0) || (prev > 0 && cur < 0))
            count++;
        prev = cur;
    }
    return count;
}

/* Argument ze SRODKOW Re/Im kuli (atan2), NIE ze srodka kuli acb_arg - zob.
 * BLAD w komentarzu na gorze: acb_arg kuli przecinajacej ujemna os rzeczywista
 * zwraca [-pi,pi] ze srodkiem 0. Kula zawierajaca 0 = argument nieokreslony:
 * wtedy ostrzezenie (wynik nie jest wiarygodny - zwiekszyc prec lub przesunac
 * kontur). */
static double
arg_sample(const arb_t lam2, double sigma, double t, slong prec)
{
    acb_t s, lam;
    double re, im, r;
    acb_init(s); acb_init(lam);
    acb_set_d_d(s, sigma, t);
    lambdaq_eval(lam, s, lam2, prec);
    if (acb_contains_zero(lam))
        fprintf(stderr, "UWAGA: kula Lambda_Q zawiera 0 w s=%.6f+%.6fi - argument nieokreslony\n", sigma, t);
    re = arf_get_d(arb_midref(acb_realref(lam)), ARF_RND_NEAR);
    im = arf_get_d(arb_midref(acb_imagref(lam)), ARF_RND_NEAR);
    r = atan2(im, re);
    acb_clear(s); acb_clear(lam);
    return r;
}

/* Suma unwrapped zmian argumentu wzdluz probek; *max_abs_d = najwieksza
 * |zmiana| miedzy kolejnymi probkami PO zawinieciu do (-pi,pi]. Jesli jest
 * bliska pi, unwrap jest niejednoznaczny (moglo byc d +- 2pi) i wynik winding
 * jest niewiarygodny - to jest ta "granica na krok argumentu" z B par.4,
 * tu tylko MIERZONA, nie dowiedziona. */
static double
unwrap_accumulate(double *args, slong n, double *max_abs_d)
{
    double total = 0.0;
    slong i;
    *max_abs_d = 0.0;
    for (i = 1; i < n; i++)
    {
        double d = args[i] - args[i - 1];
        while (d > M_PI) d -= 2 * M_PI;
        while (d < -M_PI) d += 2 * M_PI;
        if (fabs(d) > *max_abs_d) *max_abs_d = fabs(d);
        total += d;
    }
    return total;
}

/* N_tot(T) przez zasade argumentu na prostokacie [SIGMA_L,SIGMA_R]x[DELTA,T],
 * nsamp probek na kazdy brzeg (brzeg dluzszy proporcjonalnie wiecej).
 * *max_step: najwiekszy krok argumentu (zob. unwrap_accumulate). */
static double
winding_total(const arb_t lam2, double T, slong nsamp, slong prec, double *max_step)
{
    double *args;
    slong i, n_bottom, n_right, n_top, n_left, idx, total_n;
    double total_arg = 0.0;

    n_bottom = nsamp;
    n_right  = (slong)(nsamp * (T - DELTA) / (SIGMA_R - SIGMA_L)) + 2;
    n_top    = nsamp;
    n_left   = n_right;
    total_n  = n_bottom + n_right + n_top + n_left + 1;

    /* total_n punktow z 4 petli (indeksy 0..total_n-1) + 1 punkt zamykajacy
     * kontur na indeksie total_n -> potrzeba total_n+1 elementow. Blad tutaj
     * (malloc(total_n) bez +1) dal zapis args[total_n] poza tablica - heap
     * overflow, objawil sie jako "double free or corruption" przy kolejnym
     * free() daleko pozniej (2026-10-14, pierwszy przebieg zq_zeros, exit 134). */
    args = (double *) malloc(sizeof(double) * (total_n + 1));
    idx = 0;

    for (i = 0; i <= n_bottom; i++)
    {
        double sigma = SIGMA_L + (SIGMA_R - SIGMA_L) * i / n_bottom;
        args[idx++] = arg_sample(lam2, sigma, DELTA, prec);
    }
    for (i = 1; i <= n_right; i++)
    {
        double t = DELTA + (T - DELTA) * i / n_right;
        args[idx++] = arg_sample(lam2, SIGMA_R, t, prec);
    }
    for (i = 1; i <= n_top; i++)
    {
        double sigma = SIGMA_R - (SIGMA_R - SIGMA_L) * i / n_top;
        args[idx++] = arg_sample(lam2, sigma, T, prec);
    }
    for (i = 1; i <= n_left; i++)
    {
        double t = T - (T - DELTA) * i / n_left;
        args[idx++] = arg_sample(lam2, SIGMA_L, t, prec);
    }
    /* zamkniecie konturu: wrocic do pierwszego punktu */
    args[idx] = args[0];

    total_arg = unwrap_accumulate(args, idx + 1, max_step);
    free(args);
    return total_arg / (2.0 * M_PI);
}

int
main(void)
{
    slong prec = 80; /* 80 bitow ~24 cyfry. UWAGA (14.10.2026): wzor theta + niepelna gamma
                       * dzieli przez Gamma(s) ~ e^(-pi t/2), wiec traci ~2.27 bita na jednostke
                       * t. Przy T=20 zostaje ~35 z 80 bitow - wystarcza (blad Z_Q ~1e-9 wzgl.,
                       * Lambda_Q ~1e-22 bezwzgl.). Przy T=10^3 trzeba by ~2300 bitow - ta metoda
                       * NIE skaluje sie do poziomu 1 (T<=10^4) bez zmiany wzoru (przyblizone
                       * rownanie funkcyjne, B par.4 poziom 2); zob. zq_epstein.h. 200 bitow
                       * w pierwszej wersji padlo na bledzie pamieci (malloc), nie na precyzji. */
    double lam2_vals[3] = {5.0, 6.0, 21.0};
    int Ds[3] = {-20, -24, -84};
    double T = 20.0;
    double step = 0.1;
    int i;

    printf("Z3 poziom 1, pierwszy przebieg. T=%.1f, pasmo Re s in [%.1f,%.1f], prec=%ld bitow.\n",
           T, SIGMA_L, SIGMA_R, (long) prec);
    printf("Konwencja: zob. komentarz na poczatku pliku.\n\n");

    for (i = 0; i < 3; i++)
    {
        arb_t lam2;
        slong n_on;
        double n_tot_a, n_tot_b, ms_a = 0.0, ms_b = 0.0;
        double max_im = 0.0;

        arb_init(lam2);
        arb_set_d(lam2, lam2_vals[i]);

        n_on = count_online(lam2, T, step, prec, &max_im);
        n_tot_a = winding_total(lam2, T, 40, prec, &ms_a);
        n_tot_b = winding_total(lam2, T, 80, prec, &ms_b);

        printf("D=%d (lam2=%g):\n", Ds[i], lam2_vals[i]);
        printf("  max |Im Lambda_Q(1/2+it)| na gridzie = %.3e (oczekiwane ~0, kontrola rzeczywistosci)\n", max_im);
        printf("  N_on(T)  (zmiany znaku, krok %.2f) = %ld\n", step, n_on);
        printf("  N_tot(T) (zasada argumentu, 40 probek/brzeg)  = %.4f -> round %.0f, max|dArg|=%.3f (pi=%.3f)\n", n_tot_a, round(n_tot_a), ms_a, M_PI);
        printf("  N_tot(T) (zasada argumentu, 80 probek/brzeg) = %.4f -> round %.0f, max|dArg|=%.3f\n", n_tot_b, round(n_tot_b), ms_b);
        if (round(n_tot_a) != round(n_tot_b) || ms_a > 2.0 || ms_b > 2.0)
            printf("  UWAGA: niezgodnosc przy podwojeniu rozdzielczosci albo max|dArg|>2 - wynik NIEPEWNY, nie uzywac.\n");
        else
        {
            double n_tot = round(n_tot_a);
            printf("  N_off(T) = N_tot - N_on = %.0f - %ld = %.0f\n", n_tot, n_on, n_tot - n_on);
        }
        printf("\n");
        fflush(stdout);

        arb_clear(lam2);
    }

    return 0;
}

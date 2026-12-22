/* zq_rot.h: Z_Q(s) dla formy Q(m,n) = m^2 + lam2 n^2 (lam2 > 0 DOWOLNE, takze niewymierne) oraz - od 20.10.2026 (III) -
 * dla DOWOLNEJ dodatnio okreslonej formy calkowitej Q(m,n) = a m^2 + b m n + c n^2 (D = b^2 - 4ac < 0; P8: formy
 * glowne (1,1,6), (1,1,8), (1,1,15), (1,0,14), do testow takze formy nieglowne):
 * metoda theta z OBROCONYM konturem (19.10.2026, wlasne wyprowadzenie - SZKIC, do sprawdzenia
 * przez czlowieka; Z5, ewaluator poziomu 3 dla P5 i P8 w B par.3).
 *
 * Lambda(s) := pi^-s Gamma(s) Z_Q(s) = int_0^inf (theta(u) - 1) u^(s-1) du,  theta(u) = sum e^{-pi u Q(m,n)}.
 * Podzial konturu w punkcie u0 = e^{i phi}, |phi| < pi/2, zamiast u0 = 1 (kod/zq_epstein.h); na odcinku
 * [0, u0] transformacja Jacobiego theta(u) = (1/(lam u)) theta*(1/u) (Poisson), gdzie dla Q o macierzy A
 * (Q(x) = x^T A x, det A = |D|/4): lam = sqrt(det A) = sqrt|D|/2 i Q*(x) = x^T A^-1 x = (4/|D|)(c m^2 - b m n + a n^2)
 * (forma diagonalna: lam = sqrt(lam2), Q* = m^2 + n^2/lam2):
 *
 *   Lambda(s) = sum' (pi Q)^-s Gamma(s, pi Q e^{i phi})
 *             + (1/lam) sum' (pi Q*)^(s-1) Gamma(1-s, pi Q* e^{-i phi})
 *             + e^{i phi (s-1)} / (lam (s-1)) - e^{i phi s} / s,
 *
 * Gamma(a, z) = int_z^{inf e^{i arg z}} w^{a-1} e^{-w} dw (galaz glowna; promien w sektorze |arg| < pi/2).
 * phi = 0 daje wzor klasyczny. Sens obrotu: dla s = sigma + it, t > 0, skladniki obu sum maja modul
 * ~ e^{-t phi}, a Lambda ~ e^{-pi t/2}; przy phi = pi/2 - delta kasowanie wynosi tylko e^{delta t}
 * (zamiast e^{pi t/2} przy phi = 0), tj. 1.44 delta t bitow. Precyzja robocza: prec + 1.44 delta |t| + 40.
 *
 * Ogon (rygorystycznie, dla sigma <= 1; dla sigma > 1 mnoznik (1 - (sigma-1)/(pi Q cos phi))^-1):
 *   |Gamma(a, z)| <= |z|^(Re a - 1) e^{-Re z} e^{-Im a * arg z} / cos(arg z)   (calka po promieniu, |w| >= |z|),
 * wiec wyraz z Q > Q_B ma modul <= e^{-t phi} (pi Q)^-1 e^{-pi Q cos phi} / cos phi (pierwsza suma; druga
 * analogicznie z Q*). Forma diagonalna: suma po punktach poza pudlem |m| <= Bm, |n| <= Bn przez iloczyny ogonow
 * gaussowskich sum_{|m|>B} e^{-c m^2} <= 2 e^{-c B^2} / (1 - e^{-c(2B+1)}). Forma (a,b,c): suma po ELIPSIE Q <= Q_B
 * (polplaszczyzna n > 0 lub n = 0, m > 0, kazdy punkt z krotnoscia 2 za (m,n) i (-m,-n)), ogon po Q > Q_B z lematu
 * o liczbie punktow siatki (zq_rot_tail_abc). Q_B dobrane tak, by ogon < 2^-prec po podzieleniu przez |Gamma(s)|
 * (tj. wzgledem Z_Q), z marginesem; ogon jest ZAWSZE dodawany jako promien kuli, wiec Q_B wplywa tylko na koszt.
 *
 * Koszt: liczba punktow ~ lam (t/pi + prec ln2/(pi sin delta)) na sume, kazdy = jedna niepelna gamma
 * (zq_rot_gamma_upper: Arb z adaptacyjna precyzja, awaryjnie kwadratura rygorystyczna). Pomiar 19.10.2026
 * (kod/zq_rot.c, prec 64, delta 0.1): t = 100: 0.2 s, 300: 0.8 s, 1000: 4-7 s na wartosc (metoda rodzajowa: ms).
 * WALIDACJA 19.10.2026: lam2 = 5 (D = -20) wobec kod/zq_genus.h (niezalezna metoda) w s = 1/2 + it, t = 10, 100,
 * 300, 1000 oraz s = 0.8, 1.5, -0.5 + 300i: roznice < promien kuli (~1e-30), wynik niezalezny od delta (0.1, 0.3).
 * UWAGA (blad znaleziony 19.10): forma dualna musi byc liczona z dokladnym 1/lam2 (arb), nie z double -
 * zaokraglenie 2^-54 bylo wzmacniane przez e^{delta t}. Forma jest ZDEFINIOWANA przez double lam2 (dla lam2
 * niewymiernego: najblizsza liczba podwojna). Status: NUMERYCZNE z certyfikatem kulowym (ogon dowiedziony
 * powyzej, bez sprawdzenia przez czlowieka). Uzycie: zq_rot_eval(res, lam_out, s, lam2, delta, prec) (diagonalna),
 * zq_rot_eval_abc(res, lam_out, s, a, b, c, delta, prec) (forma (a,b,c)), ogolnie zq_rot_eval_f z zq_form_t.
 * WALIDACJA formy (a,b,c): kod/zq_rot_abc.c (20.10.2026 III): (1,0,5) wobec sciezki diagonalnej i zq_genus (D = -20),
 * (1,1,4) wobec zq_genus (D = -15), (1,1,6) wobec rownowaznej (1,3,8) i PARI lfunqf (kod/kontrola_abc_pari.gp),
 * tozsamosci sum klas D = -23, -31, -59, -56 wobec zeta(s) L(s, chi_D) w Arb.
 */
#ifndef ZQ_ROT_H
#define ZQ_ROT_H
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_hypgeom.h>
#include <flint/acb_calc.h>
#include <flint/arb_hypgeom.h>

static long zq_rot_nterms = 0;   /* licznik niepelnych gamm (statystyka kosztu) */
static long zq_rot_nser = 0;     /* licznik dodatkowych prob precyzji w zq_rot_gamma_upper (statystyka kosztu) */

/* forma: abc = 0: Q = m^2 + lam2 n^2 (lam2 double; sciezka z 19-20.10.2026, bez zmian liczbowych);
 *        abc = 1: Q = a m^2 + b m n + c n^2, calkowita, a, c > 0, |D| = 4ac - b^2 > 0 */
typedef struct { int abc; double lam2; long a, b, c, absD; } zq_form_t;
static void zq_form_diag(zq_form_t *F, double lam2) { F->abc = 0; F->lam2 = lam2; F->a = 1; F->b = 0; F->c = 0; F->absD = 0; }
static int zq_form_abc(zq_form_t *F, long a, long b, long c)
{
    F->abc = 1; F->lam2 = 0.0; F->a = a; F->b = b; F->c = c; F->absD = 4 * a * c - b * b;
    return (a > 0 && c > 0 && F->absD > 0);
}
/* lam = sqrt(det A): sqrt(lam2) albo sqrt|D|/2 */
static void zq_form_lam(arb_t r, const zq_form_t *F, slong wp)
{
    if (!F->abc) { arb_set_d(r, F->lam2); arb_sqrt(r, r, wp); }
    else { arb_set_si(r, F->absD); arb_sqrt(r, r, wp); arb_mul_2exp_si(r, r, -1); }
}

/* Gamma(a, z) dla |a|, |z| ~ t (19.10.2026): acb_hypgeom_gamma_upper daje kule rygorystyczne, ale traci
 * bity zaleznie od |z|/|a| (pomiar, test_arbgu: |z| <= 0.9|a|: 10-20 b; |z| ~ |a|: ~100 b; |z| = 1.2|a|, t = 10^3:
 * ~500 b; przy |z| >> |a| rozwiniecie asymptotyczne jest dokladne przy malej precyzji, a przy duzej Arb wybiera
 * 1F1 i traci wiecej). Wlasny szereg Kummera w rekurencji zespolonej traci ~0.5 b na krok (efekt zawijania
 * prostokatnych kul Arb) - porzucony. Tu: adaptacyjna precyzja - proba przy wp + 40, kontrola dokladnosci,
 * osobna proba asymptotyczna, potem podnoszenie precyzji o deficyt + 64 (max 12 prob). Wynik zawsze kula
 * rygorystyczna; licznik zq_rot_nser = liczba dodatkowych prob (statystyka kosztu). */
static long zq_rot_nasymp = 0, zq_rot_nfall = 0;
/* integrand w^{a-1} e^{-w} dla acb_calc_integrate (param = a - 1); poza obszarem holomorficznosci (kula
 * przecina (-inf, 0]) wynik nieokreslony, jak wymaga integrator */
static int
zq_rot_integrand(acb_ptr out, const acb_t w, void *param, slong order, slong prec)
{
    acb_t t;
    if (order > 1) flint_abort();
    if (order == 1 && arb_contains_nonpositive(acb_realref(w)) && arb_contains_zero(acb_imagref(w))) { acb_indeterminate(out); return 0; }
    acb_init(t);
    acb_pow(out, w, (acb_srcptr) param, prec);
    acb_neg(t, w); acb_exp(t, t, prec); acb_mul(out, out, t, prec);
    acb_clear(t); return 0;
}
/* 20.10.2026: dla KUL wejsciowych (boki pudelek w zq_cert, promien do 0.25) dokladnosc wyniku ogranicza promien
 * wejscia (|d log Gamma(a,z) / da| ~ |log z|, |d log Gamma / dz| ~ 1), nie precyzja: cel = min(wp - 8, dokl. wejscia - 24);
 * podnoszenie precyzji przerywane przy stagnacji dokladnosci (wynik jest rygorystyczny przy kazdej precyzji);
 * rekursja awaryjna ograniczona do glebokosci 3 (wczesniej bez ograniczenia -> przepelnienie stosu w tescie T = 30). */
static void
zq_rot_gamma_upper_d(acb_t res, const acb_t a, const acb_t z, slong wp, int depth)
{
    slong try = wp + 40, acc = -1, target = wp - 8, lim; int it;
    /* wejscia sa punktami (kule obslugiwane w zq_rot_eval przez enklozure Taylora), wiec lim jest ogromne; zabezpieczenie na wypadek
     * kul: cel nie wyzej niz dokladnosc wejscia - 24 b. UWAGA: bez reguly "stagnacji" (20.10, usunieta tego samego dnia):
     * Arb przy |z| ~ |a| zwraca skonczone kule o promieniu 10^38 niezaleznie od precyzji - musi zadzialac calka awaryjna. */
    lim = acb_rel_accuracy_bits(a); if (acb_rel_accuracy_bits(z) < lim) lim = acb_rel_accuracy_bits(z);
    if (lim < target + 24) target = lim - 24;
    for (it = 0; it < 12; it++)
    {
        acb_hypgeom_gamma_upper(res, a, z, 0, try);
        if (acb_is_finite(res))
        {
            acc = acb_rel_accuracy_bits(res);
            if (acc >= target) return;
        }
        else acc = -try;
        if (it == 0)
        {
            acb_t tmp; acb_init(tmp);
            acb_hypgeom_gamma_upper_asymp(tmp, a, z, 0, wp + 40);
            if (acb_is_finite(tmp) && acb_rel_accuracy_bits(tmp) >= target) { acb_set(res, tmp); acb_clear(tmp); zq_rot_nasymp++; return; }
            acb_clear(tmp);
        }
        zq_rot_nser++;
        try += (acc < target ? (target - acc) : 0) + 64;
        if (try > 60000) break;
    }
    if (depth >= 3) { if (!acb_is_finite(res)) acb_indeterminate(res); return; }
    {   /* awaryjnie (|z| ~ |a|, gdzie Arb daje kule o promieniu 10^10^5): Gamma(a,z) = Gamma(a,z1) + int_z^{z1} w^{a-1} e^{-w} dw,
         * z1 = 1.15 z na tym samym promieniu; calka rygorystyczna (acb_calc_integrate, odcinek bez punktu rozgalezienia) */
        acb_t z1, am1, I; mag_t tol; double sg = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR), t = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
        double az = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
        double phi = atan2(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR));
        double l2 = (-t * phi - az * cos(phi) + (sg - 1.0) * log(az)) / M_LN2;   /* log2 skali |w^{a-1} e^{-w}| w z */
        acb_init(z1); acb_init(am1); acb_init(I); mag_init(tol);
        acb_mul_si(z1, z, 115, wp + 200); acb_div_si(z1, z1, 100, wp + 200);
        zq_rot_gamma_upper_d(res, a, z1, wp + 8, depth + 1);
        acb_sub_ui(am1, a, 1, wp + 200);
        mag_set_ui_2exp_si(tol, 1, (slong) floor(l2) - wp - 20);
        acb_calc_integrate(I, zq_rot_integrand, am1, z, z1, wp + 20, tol, NULL, wp + 60);
        acb_add(res, res, I, wp + 60);
        zq_rot_nfall++;
        acb_clear(z1); acb_clear(am1); acb_clear(I); mag_clear(tol);
    }
}
static void
zq_rot_gamma_upper(acb_t res, const acb_t a, const acb_t z, slong wp) { zq_rot_gamma_upper_d(res, a, z, wp, 0); }

/* ======================= forma diagonalna m^2 + lam2 n^2 (sciezka z 19-20.10.2026) ======================= */

/* suma' po punktach (m,n) != (0,0) pudla: f(Q) = (pi Q)^(-a) Gamma(a, pi Q e^{i phi}) z a = s albo
 * (pi Q*)^(a-1)... - ogolnie wyraz = (pi Q)^(p) Gamma(a, pi Q e^{i phi}), p = -s (pierwsza) albo s-1 (druga). */
static void
zq_rot_sum(acb_t res, const acb_t a, const acb_t p, double lam2, int dual /* 1: Q* = m^2 + n^2/lam2 */, double phi,
           long Bm, long Bn, slong wp)
{
    acb_t z, g, term, piq, eiphi; arb_t q, pi, lam;
    long m, n; double c2 = dual ? 1.0 / lam2 : lam2;
    /* z musi miec promien <= 2^-(wp + g), bo szereg Kummera wzmacnia niepewnosc argumentu o 2^g,
     * g <= 1.44 |z| (wzrost wyrazow do |a + k| = |z|); stad wyzsza precyzja wpz tylko dla z */
    slong wpz = wp + (slong) (1.5 * M_PI * ((double) Bm * Bm + c2 * (double) Bn * Bn)) + 64;
    acb_init(z); acb_init(g); acb_init(term); acb_init(piq); acb_init(eiphi); arb_init(q); arb_init(pi); arb_init(lam);
    arb_const_pi(pi, wpz); arb_set_d(lam, lam2);    /* forma jest ZDEFINIOWANA przez double lam2; dualna: dokladne 1/lam2 w arb */
    arb_set_d(acb_realref(eiphi), phi); arb_zero(acb_imagref(eiphi));
    acb_mul_onei(eiphi, eiphi); acb_exp(eiphi, eiphi, wpz);         /* e^{i phi} */
    acb_zero(res);
    for (m = 0; m <= Bm; m++)
        for (n = 0; n <= Bn; n++)
        {
            int mult;
            if (m == 0 && n == 0) continue;
            mult = (m > 0 && n > 0) ? 4 : 2;
            /* Q = m^2 + c2 n^2 w arytmetyce kulowej (c2 jako double; dla lam2 niewymiernego c2 jest
             * zaokraglone - patrz zq_rot_eval: lam2 przekazywane jako arb bylby dokladniejszy; tu forma
             * jest DEFINIOWANA przez double c2, co dla P5 oznacza lam2 = najblizsza liczba podwojna) */
            /* 20.10.2026: precyzja z osobno dla kazdego wyrazu (wzmocnienie 2^g, g <= 1.44 |z| = 1.44 pi Q tego wyrazu,
             * a nie najwiekszego w pudle) - wyrazy o duzym |z| sa tanie */
            slong wpzk = wp + (slong) (1.5 * M_PI * ((double) m * m + c2 * (double) n * n)) + 64;
            arb_set_si(q, n * n);
            if (dual) arb_div(q, q, lam, wpzk); else arb_mul(q, q, lam, wpzk);
            arb_add_si(q, q, m * m, wpzk);                            /* Q albo Q* (bez zaokraglenia 1/lam2 do double) */
            arb_mul(q, q, pi, wpzk);                                  /* pi Q */
            acb_set_arb(piq, q);
            acb_mul(z, piq, eiphi, wpzk);                             /* pi Q e^{i phi}, precyzja wpzk */
            zq_rot_gamma_upper(g, a, z, wp); zq_rot_nterms++;
            if (getenv("ZQ_ROT_DEBUG") && (!acb_is_finite(g) || acb_rel_accuracy_bits(g) < wp - 8))
            { printf("    [debug] zly wyraz m=%ld n=%ld |z|=%.1f |a|=%.1f dokl=%ld b\n", m, n, arf_get_d(arb_midref(q), ARF_RND_NEAR), hypot(arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR)), (long) acb_rel_accuracy_bits(g)); }
            acb_pow(term, piq, p, wp);                                /* (pi Q)^p */
            acb_mul(term, term, g, wp);
            acb_mul_si(term, term, mult, wp);
                        acb_add(res, res, term, wp);
        }
    acb_clear(z); acb_clear(g); acb_clear(term); acb_clear(piq); acb_clear(eiphi); arb_clear(q); arb_clear(pi); arb_clear(lam);
}

/* ogon jednej sumy: wyraz (pi Q)^p Gamma(a, pi Q e^{+-i phi}) ma |.| <= (pi Q)^(Re p + Re a - 1) e^{-t phi} e^{-pi Q cos phi}
 * / cos phi = (pi Q)^-1 e^{-t phi} e^{-c Q} / cos phi (w obu sumach Re p + Re a = 0), c = pi cos phi, o ile ex := Re a - 1 <= 0;
 * dla ex > 0 (|w|^ex rosnie na promieniu) mnoznik (1 - ex/(c Q_B))^-1. Suma po punktach poza pudlem:
 * (pi Q_B)^-1 [ G(Bm, c) H(c c2) + H(c) G(Bn, c c2) ], G(B, c) = 2 e^{-c B^2}/(1 - e^{-c(2B+1)}) >= sum_{|m|>B} e^{-c m^2},
 * H(c) = 1 + 2 e^{-c}/(1 - e^{-c}) >= sum_n e^{-c n^2}; Q_B = min Q poza pudlem >= min(Bm^2, c2 Bn^2).
 * 20.10.2026: wynik jako mag_t, e^{-t phi} liczone w arb (w double niedomiar dla t > 450 dawal ogon 0 - niescisle);
 * cf = mnoznik stalej c (1: wartosc; 0.5: ogon pochodnej w zq_rot_dtail); czynnik double ma margines 1.5. */
static void
zq_rot_tail(mag_t res, double t, double phi, double ex, double c2, long Bm, long Bn, double cf)
{
    double c = cf * M_PI * cos(phi), QB = fmin((double) Bm * Bm, c2 * (double) Bn * Bn);
    double G1 = 2.0 * exp(-c * (double) Bm * Bm) / (1.0 - exp(-c * (2.0 * Bm + 1.0)));
    double G2 = 2.0 * exp(-c * c2 * (double) Bn * Bn) / (1.0 - exp(-c * c2 * (2.0 * Bn + 1.0)));
    double H1 = 1.0 + 2.0 * exp(-c) / (1.0 - exp(-c)), H2 = 1.0 + 2.0 * exp(-c * c2) / (1.0 - exp(-c * c2));
    double pw = 1.0 / (M_PI * QB * cos(phi));
    arb_t x; mag_t f;
    if (ex > 0) { double d = 1.0 - ex / (c * QB); if (d <= 0) { mag_inf(res); return; } pw /= d; }
    arb_init(x); mag_init(f);
    arb_set_d(x, -t * phi); arb_exp(x, x, 64); arb_get_mag(res, x);        /* e^{-t phi} bez niedomiaru */
    mag_set_d(f, pw * (G1 * H2 + H1 * G2) * 1.5); mag_mul(res, res, f);
    arb_clear(x); mag_clear(f);
}

/* ogon k-tej POCHODNEJ po s (20.10.2026): wyraz k-tej pochodnej (pi Q)^p Gamma(a,z) po s = sum_i C(k,i) (log pi Q)^{k-i} d_a^i Gamma;
 * |d_a^i Gamma(a,z)| <= E int_R^inf rho^{Re a-1} (log rho + phi)^i e^{-C rho} <= E R^{Re a-1} e^{-CR} (log R + phi + i/(CR))^i / C
 * (calkowanie przez czesci: int_R^inf (log rho+phi)^i e^{-C rho} <= e^{-CR}/C (log R + phi + i/(CR))^i, Re a - 1 <= 0 w ogonie
 * z poprawka jak w zq_rot_tail), a dwumianowo sum_i C(k,i) (log R)^{k-i} (log R + phi + i/(CR))^i <= (2 log R + phi + k/(CR))^k.
 * e^{-cQ} (2 log pi Q + phi + k/(cQ))^k <= e^{-cQ/2} g_k(Q_B) dla Q >= Q_B, g_k(Q) = e^{-cQ/2}(2 log pi Q + phi + k/(cQ))^k
 * maleje, gdy c Q_B >= 2k (wtedy (c/2) F >= k F', F' <= 2/Q).
 * 20.10.2026 (III): dla ex = Re a - 1 > 0 zamiana rho^ex <= R^ex e^{ex (rho/R - 1)} daje stala C' = C - ex/R zamiast C w calce przez
 * czesci, wiec wyraz k/(CR) staje sie k/(C'R) = k/(c Q - ex); uzywamy k/(c Q_B - ex) (malejace w Q). Czynnik 1/(1 - ex/(cQ_B))
 * wchodzi przez zq_rot_tail (z cf = 0.5: konserwatywnie). Roznica wobec wersji z pilota P5 (k/(cQ_B)): < 10^-3 wzglednie
 * przy c Q_B >= 50, ex <= 2.5 - w granicach marginesu 1.01. */
static void
zq_rot_dtailk(mag_t res, int k, double t, double phi, double ex, double c2, long Bm, long Bn)
{
    double c = M_PI * cos(phi), QB = fmin((double) Bm * Bm, c2 * (double) Bn * Bn), cp = c * QB - fmax(ex, 0.0), g; mag_t f;
    if (c * QB < 2.0 * k || cp <= 0.0) { mag_inf(res); return; }
    g = exp(-0.5 * c * QB) * pow(2.0 * log(M_PI * QB) + phi + (double) k / cp, k) * 1.01;
    zq_rot_tail(res, t, phi, ex, c2, Bm, Bn, 0.5);
    mag_init(f); mag_set_d(f, g); mag_mul(res, res, f); mag_clear(f);
}

/* kres gorny kappa^{-x} Gamma(x, kappa) (= int_1^inf u^{x-1} e^{-kappa u} du), double w gore; kappa >= 1: postac zamknieta
 * Gamma(x, y) <= y^{x-1} e^{-y} sum_{j<=n} prod_{i<=j} (x-i) / y^j, n = max(0, ceil(x-1)) (iterowane Gamma(x,y) = y^{x-1}e^{-y} + (x-1)Gamma(x-1,y),
 * Gamma(x-n, y) <= y^{x-n-1} e^{-y} dla x-n <= 1; czynniki x-i >= 0 dla i <= n <= x); kappa < 1: Arb. */
static double
zq_rot_gk(double x, double kappa, slong wp)
{
    if (kappa >= 1.0)
    {
        double yy = kappa * (1.0 - 1e-14), S = 1.0, P = 1.0; int n = (x > 1.0) ? (int) ceil(x - 1.0) : 0, jj;
        for (jj = 1; jj <= n; jj++) { P *= (x - jj) / yy; S += P; }
        return exp(-yy) * S / yy * 1.001;                       /* kappa^{-x} y^{x-1} e^{-y} S = e^{-y} S / y (y = kappa) */
    }
    else
    {
        arb_t xa, y, g, h; arf_t ub; double r;
        arb_init(xa); arb_init(y); arb_init(g); arb_init(h); arf_init(ub);
        arb_set_d(xa, x); arb_set_d(y, kappa);
        arb_hypgeom_gamma_upper(g, xa, y, 0, wp); arb_neg(h, xa); arb_pow(h, y, h, wp); arb_mul(g, g, h, wp);
        if (arb_is_finite(g)) { arb_get_ubound_arf(ub, g, wp); r = arf_get_d(ub, ARF_RND_CEIL); } else r = INFINITY;
        arb_clear(xa); arb_clear(y); arb_clear(g); arb_clear(h); arf_clear(ub);
        return r;
    }
}

/* ---- kres gorny k-tej pochodnej sumy po pudle (20.10.2026; wyprowadzenie: kod/zq_rot_oszacowania.md sekcje 6-7, SZKIC;
 * zaostrzenie z recenzji agentow 20.10: kres LACZNY wyrazu) ----
 * W obu sumach p = -a (suma 1: a = s, p = -s; suma 2: a = 1-s, p = s-1), wiec wyraz F(a) = (pi Q)^{-a} Gamma(a, R e^{+-i phi})
 * = e^{+-i phi a} int_1^inf u^{a-1} e^{-R e^{+-i phi} u} du (podstawienie w = R u e^{+-i phi}). Stad dla a w prostokacie (Re a <= xa,
 * |Im a| >= T0, zgodne znaki Im a i arg z - dla Im s < 0 zq_irr_eval sprzega):
 *   |d^k F / da^k| <= E int_1^inf u^{xa-1} (phi + log u)^k e^{-kappa u} du,   E = e^{-T0 phi}, kappa = C R, C = cos phi,
 * a z log u <= 4 u^{1/4} (u >= 1) dwumianowo: <= E sum_j C(k,j) phi^{k-j} 4^j kappa^{-(xa + j/4)} Gamma(xa + j/4, kappa).
 * Bez czynnika log R, bez R^{Re p} i bez podzialu R >< 1 (poprzednia wersja: Leibniz z |log R|^{k-i}, 2-36x luzniejsza). d/ds = +- d/da.
 * Rachunki w double (kresy w gore, margines 1.001); czynnik E w arb (niedomiar double dla t > 450).
 * UWAGA: kresy po module traca czynnik ~1/C ~ t/c wobec prawdziwej wielkosci (brak kasowania oscylacji), dlatego kule sa liczone
 * enklozura Taylora 3. rzedu, a M_3 wchodzi tylko do reszty ~ r^3. */
static const double zq_rot_binom[4][4] = {{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
static void
zq_rot_dboxk(mag_t res, int k, double xa, double T0, double c2, double phi, long Bm, long Bn, slong wp)
{
    double C = cos(phi), sum = 0.0;
    arb_t eE, t1, t2; mag_t mg; long m, nn; int jj;
    arb_init(eE); arb_init(t1); arb_init(t2); mag_init(mg);
    arb_set_d(t1, T0); arb_set_d(t2, phi); arb_mul(t1, t1, t2, wp); arb_neg(t1, t1); arb_exp(eE, t1, wp);   /* E = e^{-T0 phi} */
    for (m = 0; m <= Bm; m++)
        for (nn = 0; nn <= Bn; nn++)
        {
            int mult; double Q, kappa, term = 0.0;
            if (m == 0 && nn == 0) continue;
            mult = (m > 0 && nn > 0) ? 4 : 2;
            Q = (double) m * m + c2 * (double) nn * nn; kappa = C * M_PI * Q;
            for (jj = 0; jj <= k; jj++) term += zq_rot_binom[k][jj] * pow(phi, k - jj) * pow(4.0, jj) * zq_rot_gk(xa + 0.25 * jj, kappa, wp);
            sum += mult * term;
        }
    mag_set_d(mg, sum * 1.001); arb_get_mag(res, eE); mag_mul(res, res, mg);
    arb_clear(eE); arb_clear(t1); arb_clear(t2); mag_clear(mg);
}

/* ======================= forma (a,b,c) calkowita (20.10.2026 III) =======================
 * Punkty siatki: polplaszczyzna {n >= 1, m dowolne} u {n = 0, m >= 1}, kazdy z krotnoscia 2 (Q(-x) = Q(x)); dla b != 0
 * nie ma symetrii (m,n) -> (m,-n). Sumujemy po ELIPSIE Q <= X (forma: Q = Q'(m,n) = a m^2 + b m n + c n^2 calkowite;
 * dualna: Q = Q* = 4 Q'(m,n)/|D| z Q' = (c,-b,a), wiec Q* <= X <=> Q' <= |D| X/4). Zakres m przy ustalonym n:
 * A m^2 + B n m + C n^2 <= Xp <=> m w [(-Bn - sqrt(d))/(2A), (-Bn + sqrt(d))/(2A)], d = 4 A Xp - |D| n^2
 * (rachunek w double z marginesem +-1, a kazdy punkt sprawdzany DOKLADNIE w arytmetyce calkowitej; punkt z Q > X
 * pominiety w sumie jest w ogonie; punkt z Q <= X nie moze byc pominiety, bo ogon obejmuje tylko Q > X). */
static void
zq_abc_mrange(long A, long B, long absD, long n, double Xp, long *mlo, long *mhi)
{
    double disc = 4.0 * (double) A * Xp - (double) absD * (double) n * (double) n, sq;
    if (disc < 0.0) { *mlo = 1; *mhi = 0; return; }
    sq = sqrt(disc);
    *mlo = (long) floor((-(double) B * n - sq) / (2.0 * A)) - 1;
    *mhi = (long) ceil((-(double) B * n + sq) / (2.0 * A)) + 1;
}
/* iteracja po punktach elipsy: makro wariadyczne (cialo z przecinkami) wywolujace cialo z (m, n, qi) dla kazdego punktu polplaszczyzny z Q'(m,n) <= Xp */
#define ZQ_ABC_FOREACH(A, B, C, absD, Xp, m, n, qi, ...) do { \
    long nmax_ = (long) floor(sqrt(4.0 * (double) (A) * (Xp) / (double) (absD))) + 1, mlo_, mhi_; \
    for (n = 0; n <= nmax_; n++) { \
        if (n == 0) { mlo_ = 1; mhi_ = (long) floor(sqrt((Xp) / (double) (A))) + 1; } \
        else zq_abc_mrange((A), (B), (absD), n, (Xp), &mlo_, &mhi_); \
        for (m = mlo_; m <= mhi_; m++) { \
            qi = (long long) (A) * m * m + (long long) (B) * m * n + (long long) (C) * n * n; \
            if ((double) qi > (Xp)) continue; \
            __VA_ARGS__ \
        } } } while (0)

/* suma po elipsie Q <= X: wyraz (pi Q)^p Gamma(a, pi Q e^{i phi}) (phi ze znakiem: +phi dla sumy 1, -phi dla sumy 2) */
static void
zq_rot_sum_abc(acb_t res, const acb_t a, const acb_t p, const zq_form_t *F, int dual, double phi, double X, slong wp)
{
    acb_t z, g, term, piq, eiphi; arb_t q, pi;
    long A = dual ? F->c : F->a, B = dual ? -F->b : F->b, C = dual ? F->a : F->c, m, n; long long qi;
    double Xp = dual ? nextafter(X * (double) F->absD / 4.0, INFINITY) : X;   /* prog W GORE (recenzja 20.10 III): punkt z Q* <= X nie moze wypasc z sumy i z ogona przez zaokraglenie */
    slong wpz = wp + (slong) (1.5 * M_PI * X) + 64;                 /* najwyzsza precyzja z w elipsie (Q <= X) */
    acb_init(z); acb_init(g); acb_init(term); acb_init(piq); acb_init(eiphi); arb_init(q); arb_init(pi);
    arb_const_pi(pi, wpz);
    arb_set_d(acb_realref(eiphi), phi); arb_zero(acb_imagref(eiphi)); acb_mul_onei(eiphi, eiphi); acb_exp(eiphi, eiphi, wpz);
    acb_zero(res);
    ZQ_ABC_FOREACH(A, B, C, F->absD, Xp, m, n, qi, {
        double Qd = dual ? 4.0 * (double) qi / (double) F->absD : (double) qi;
        slong wpzk = wp + (slong) (1.5 * M_PI * Qd) + 64;
        arb_set_si(q, (slong) qi);                                          /* Q' dokladnie */
        if (dual) { arb_mul_2exp_si(q, q, 2); arb_div_ui(q, q, (ulong) F->absD, wpzk); }   /* Q* = 4 Q'/|D| (kula) */
        arb_mul(q, q, pi, wpzk);                                            /* pi Q */
        acb_set_arb(piq, q);
        acb_mul(z, piq, eiphi, wpzk);                                       /* pi Q e^{+-i phi} */
        zq_rot_gamma_upper(g, a, z, wp); zq_rot_nterms++;
        if (getenv("ZQ_ROT_DEBUG") && (!acb_is_finite(g) || acb_rel_accuracy_bits(g) < wp - 8))
        { printf("    [debug] zly wyraz m=%ld n=%ld |z|=%.1f dokl=%ld b\n", m, n, arf_get_d(arb_midref(q), ARF_RND_NEAR), (long) acb_rel_accuracy_bits(g)); }
        acb_pow(term, piq, p, wp); acb_mul(term, term, g, wp);
        acb_mul_2exp_si(term, term, 1);                                     /* krotnosc 2: (m,n) i (-m,-n) */
        acb_add(res, res, term, wp);
    });
    acb_clear(z); acb_clear(g); acb_clear(term); acb_clear(piq); acb_clear(eiphi); arb_clear(q); arb_clear(pi);
}

/* LEMAT (liczba punktow siatki; SZKIC 20.10.2026 III): dla dodatnio okreslonej formy Q(x) = x^T A x na R^2
 *   N(X) := #{x in Z^2 : Q(x) <= X} <= (pi / sqrt(det A)) (sqrt X + rho)^2,   rho := sup_{|y_i| <= 1/2} sqrt(Q(y)) <= sqrt((a + |b| + c)/4),
 * bo kwadraty jednostkowe x + [-1/2,1/2]^2 wokol punktow z Q(x) <= X sa rozlaczne, maja pole 1 i leza w elipsie
 * Q <= (sqrt X + rho)^2 (nierownosc trojkata dla normy sqrt Q), ktorej pole wynosi pi (sqrt X + rho)^2 / sqrt(det A).
 * Forma: det A = |D|/4, K := pi/sqrt(det A) = 2 pi / sqrt|D|, rho^2 <= (a + |b| + c)/4;
 * dualna Q* = x^T A^-1 x: det = 4/|D|, K* = pi sqrt|D| / 2, (a*, b*, c*) = (4c, -4b, 4a)/|D| => rho*^2 <= (a + |b| + c)/|D|.
 * OGON: sum_{Q(x) > X} e^{-c Q(x)} = int_X^inf e^{-cY} dN(Y) <= int_X^inf c e^{-cY} N(Y) dY (Abel, N niemalejace, wyraz brzegowy <= 0)
 *   <= K e^{-cX} [ X + 1/c + 2 rho (sqrt X + 1/(2 c sqrt X)) + rho^2 ]   (sqrt Y <= sqrt X + (Y - X)/(2 sqrt X) dla Y >= X).
 * Wyraz z Q > X ma modul <= (pi X)^-1 e^{-t phi} e^{-cQ} / cos phi [x (1 - ex/(cX))^-1 dla ex > 0], c = cf pi cos phi, jak w zq_rot_tail. */
static void
zq_abc_krho(const zq_form_t *F, int dual, double *K, double *rho)
{
    double sD = sqrt((double) F->absD), s = (double) (F->a + labs(F->b) + F->c);
    if (!dual) { *K = 2.0 * M_PI / sD; *rho = sqrt(s / 4.0); }
    else       { *K = M_PI * sD / 2.0; *rho = sqrt(s / (double) F->absD); }
    *K *= 1.0001; *rho *= 1.0001;                                  /* zaokraglenia double w gore */
}
static void
zq_rot_tail_abc(mag_t res, double t, double phi, double ex, double K, double rho, double X, double cf)
{
    double c = cf * M_PI * cos(phi), pw = 1.0 / (M_PI * X * cos(phi)), P;
    arb_t x; mag_t f;
    if (ex > 0) { double d = 1.0 - ex / (c * X); if (d <= 0) { mag_inf(res); return; } pw /= d; }
    P = X + 1.0 / c + 2.0 * rho * (sqrt(X) + 1.0 / (2.0 * c * sqrt(X))) + rho * rho;
    arb_init(x); mag_init(f);
    arb_set_d(x, -t * phi - c * X); arb_exp(x, x, 64); arb_get_mag(res, x);     /* e^{-t phi - c X} bez niedomiaru */
    mag_set_d(f, pw * K * P * 1.5); mag_mul(res, res, f);
    arb_clear(x); mag_clear(f);
}
/* ogon k-tej pochodnej (jak zq_rot_dtailk, ogon z lematu o punktach siatki) */
static void
zq_rot_dtailk_abc(mag_t res, int k, double t, double phi, double ex, double K, double rho, double X)
{
    double c = M_PI * cos(phi), cp = c * X - fmax(ex, 0.0), g; mag_t f;
    if (c * X < 2.0 * k || cp <= 0.0) { mag_inf(res); return; }
    g = exp(-0.5 * c * X) * pow(2.0 * log(M_PI * X) + phi + (double) k / cp, k) * 1.01;
    zq_rot_tail_abc(res, t, phi, ex, K, rho, X, 0.5);
    mag_init(f); mag_set_d(f, g); mag_mul(res, res, f); mag_clear(f);
}
/* kres k-tej pochodnej sumy po elipsie (jak zq_rot_dboxk; krotnosc 2) */
static void
zq_rot_dboxk_abc(mag_t res, int k, double xa, double T0, const zq_form_t *F, int dual, double phi, double X, slong wp)
{
    double C = cos(phi), sum = 0.0, Xp = dual ? nextafter(X * (double) F->absD / 4.0, INFINITY) : X;
    long A = dual ? F->c : F->a, B = dual ? -F->b : F->b, Cc = dual ? F->a : F->c, m, n; long long qi;
    arb_t eE, t1, t2; mag_t mg; int jj;
    arb_init(eE); arb_init(t1); arb_init(t2); mag_init(mg);
    arb_set_d(t1, T0); arb_set_d(t2, phi); arb_mul(t1, t1, t2, wp); arb_neg(t1, t1); arb_exp(eE, t1, wp);   /* E = e^{-T0 phi} */
    ZQ_ABC_FOREACH(A, B, Cc, F->absD, Xp, m, n, qi, {
        double Q = dual ? 4.0 * (double) qi / (double) F->absD : (double) qi, kappa = C * M_PI * Q, term = 0.0;
        for (jj = 0; jj <= k; jj++) term += zq_rot_binom[k][jj] * pow(phi, k - jj) * pow(4.0, jj) * zq_rot_gk(xa + 0.25 * jj, kappa, wp);
        sum += 2.0 * term;
    });
    mag_set_d(mg, sum * 1.001); arb_get_mag(res, eE); mag_mul(res, res, mg);
    arb_clear(eE); arb_clear(t1); arb_clear(t2); mag_clear(mg);
}

/* ======================= czesc wspolna ======================= */

/* delta_eff = min(delta, cmax / |t|): kasowanie wyrazow e^{delta t} ograniczone do e^{cmax}; dla kul (reszta Taylora ~ e^{delta t})
 * cmax male (ZQ_ROT_CMAX, 1), dla punktow tylko precyzja +1.44 cmax bitow (ZQ_ROT_CMAX_PT, 8); koszt pudla ~ t / cmax. */
static double zq_rot_cmax = -1.0, zq_rot_cmax_pt = 8.0;

/* S1(pt) + S2(pt)/lam w PUNKCIE pt (z ogonami dla prostokata [slo,shi] x [tlo, .] zawierajacego pt);
 * forma diagonalna: pudla Bm,Bn (Q) i Bm2,Bn2 (Q*); forma (a,b,c): elipsy Q <= QB, Q* <= QB */
static void
zq_rot_sumy_f(acb_t L, const acb_t pt, const zq_form_t *F, double phi, long Bm, long Bn, long Bm2, long Bn2, double QB,
              double tlo, double slo, double shi, slong wp)
{
    acb_t S1, S2, a2, p1, p2; arb_t r; mag_t err;
    acb_init(S1); acb_init(S2); acb_init(a2); acb_init(p1); acb_init(p2); arb_init(r); mag_init(err);
    acb_neg(p1, pt);                                   /* p = -s */
    acb_sub_ui(a2, pt, 1, wp); acb_neg(a2, a2);        /* 1 - s */
    acb_sub_ui(p2, pt, 1, wp);                         /* s - 1 */
    if (!F->abc)
    {
        zq_rot_sum(S1, pt, p1, F->lam2, 0, phi, Bm, Bn, wp);
        zq_rot_tail(err, tlo, phi, shi - 1.0, F->lam2, Bm, Bn, 1.0); acb_add_error_mag(S1, err);      /* ex = Re s - 1 (kres gorny) */
        zq_rot_sum(S2, a2, p2, F->lam2, 1, -phi, Bm2, Bn2, wp);
        zq_rot_tail(err, tlo, phi, -slo, 1.0 / F->lam2, Bm2, Bn2, 1.0); acb_add_error_mag(S2, err);   /* ex = Re(1-s) - 1 = -sigma (kres: -slo) */
    }
    else
    {
        double K, rho;
        zq_rot_sum_abc(S1, pt, p1, F, 0, phi, QB, wp);
        zq_abc_krho(F, 0, &K, &rho); zq_rot_tail_abc(err, tlo, phi, shi - 1.0, K, rho, QB, 1.0); acb_add_error_mag(S1, err);
        zq_rot_sum_abc(S2, a2, p2, F, 1, -phi, QB, wp);
        zq_abc_krho(F, 1, &K, &rho); zq_rot_tail_abc(err, tlo, phi, -slo, K, rho, QB, 1.0); acb_add_error_mag(S2, err);
    }
    if (getenv("ZQ_ROT_DEBUG")) { printf("    [debug] S1 = "); acb_printn(S1, 15, 0); printf("\n    [debug] S2 = "); acb_printn(S2, 15, 0); printf(" ogon2=%.2e\n", mag_get_d(err)); }
    zq_form_lam(r, F, wp); acb_div_arb(S2, S2, r, wp);
    acb_add(L, S1, S2, wp);
    acb_clear(S1); acb_clear(S2); acb_clear(a2); acb_clear(p1); acb_clear(p2); arb_clear(r); mag_clear(err);
}

/* Z_Q(s) i Lambda(s) (lam_out moze byc NULL). delta = pi/2 - phi > 0. Zwraca 0 (wynik nieokreslony), gdy t < -1
 * (uzyj sprzezenia Z_Q(conj s) = conj Z_Q(s)).
 * s moze byc KULA (boki prostokatow w zq_cert): L(s) := S1 + S2/lam na kuli S przez enklozure Taylora 3. rzedu wokol srodka m:
 *   L(S) ⊂ L(m) + D1 u + D2 u^2/2 + 0.26 M3 r^3 D(0,1),  u = S - m, r = max |u|,
 *   D1 = (-3 L(m) + 4 L(m+h) - L(m+2h))/(2h), D2 = (L(m) - 2 L(m+h) + L(m+2h))/h^2, h = r/10 w kierunku wiekszego promienia,
 *   |D1 - L'(m)| <= h^2 M3, |D2 - L''(m)| <= (5/3) h M3 (reszta Taylora z calka), M3 = kres |L^{(3)}| na S (zq_rot_dboxk + zq_rot_dtailk);
 *   razem reszta <= M3 (r^3/6 + r h^2 + (5/6) r^2 h) = 0.26 M3 r^3 (dla h = r/10).
 * Wyrazy brzegowe, pi^s i 1/Gamma(s) z kula s w Arb. Powod (test 20.10): kule przez Gamma Arb bezuzyteczne (promien a wzmacniany
 * e^{|z|}), oszacowanie Lipschitza 1. rzedu traci czynnik ~t (promien 10^4 r przy t = 400): 3. rzad daje reszte ~ r^3. */
static int
zq_rot_eval_f(acb_t res, acb_t lam_out, const acb_t s, const zq_form_t *F, double delta, slong prec)
{
    double sigma = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR), rs = mag_get_d(arb_radref(acb_realref(s)));
    double t = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR), rt = mag_get_d(arb_radref(acb_imagref(s)));
    double slo = sigma - rs, shi = sigma + rs, tlo = t - rt, thi = t + rt, sdev = fmax(fabs(slo - 0.5), fabs(shi - 0.5));
    double tmax = fmax(fmax(fabs(thi), fabs(tlo)), 1.0), phi, QB, target, lam2 = F->abc ? (double) F->absD / 4.0 : F->lam2;
    int ball = (rs > 0.0 || rt > 0.0);
    slong wp;
    acb_t L0, pb, sm, tmp, eiphi, lamc; arb_t r;
    long Bm = 0, Bn = 0, Bm2 = 0, Bn2 = 0;
    if (zq_rot_cmax < 0)
    {
        /* kule: koszt ~ (liczba kul ~ e^{c/3} / c^{0.27}) x (koszt sumy ~ 1/c) minimalny przy c ~ 3-4 (reszta Taylora ~ M3 r^3, M3 ~ e^c / c^0.8) */
        zq_rot_cmax = getenv("ZQ_ROT_CMAX") ? atof(getenv("ZQ_ROT_CMAX")) : 3.0;
        zq_rot_cmax_pt = getenv("ZQ_ROT_CMAX_PT") ? atof(getenv("ZQ_ROT_CMAX_PT")) : 8.0;
    }
    {
        double cm = ball ? zq_rot_cmax : zq_rot_cmax_pt;
        if (delta * tmax > cm) delta = cm / tmax;
    }
    phi = M_PI / 2 - delta;
    wp = prec + (slong) (1.4427 * delta * tmax) + 40;
    if (tlo < -1.0) { acb_indeterminate(res); if (lam_out) acb_indeterminate(lam_out); return 0; }
    /* pudlo: wymagane e^{-pi Q_B cos phi} e^{-t phi} / |Gamma(s)| < 2^-(prec+10); |Gamma(sigma+it)| >= ~ e^{-pi t/2} t^(sigma-1/2) sqrt(2 pi);
     * dla kuli: najgorszy przypadek t = thi (w delta t), sigma skrajne; e^{-t phi} w ogonie z t = tlo */
    target = (prec + 10) * M_LN2 + delta * fabs(thi) + 4.0 + sdev * log(fmax(fabs(thi), 1.0)) + 2.0 * log(fmax(fabs(thi), 1.0)) + rt * phi;
    QB = target / (M_PI * cos(phi)) + 2.0;
    if (!F->abc)
    {
        Bm = (long) ceil(sqrt(QB)) + 1; Bn = (long) ceil(sqrt(QB / lam2)) + 1;      /* dla Q  */
        Bm2 = (long) ceil(sqrt(QB)) + 1; Bn2 = (long) ceil(sqrt(QB * lam2)) + 1;    /* dla Q* */
    }
    acb_init(L0); acb_init(pb); acb_init(sm); acb_init(tmp); acb_init(eiphi); acb_init(lamc); arb_init(r);
    acb_get_mid(sm, s);
    if (getenv("ZQ_ROT_DEBUG")) printf("    [debug] delta=%.4g wp=%ld QB=%.1f Bm=%ld Bn=%ld Bm2=%ld Bn2=%ld kula=%d abc=%d\n", delta, (long) wp, QB, Bm, Bn, Bm2, Bn2, ball, F->abc);
    zq_rot_sumy_f(L0, sm, F, phi, Bm, Bn, Bm2, Bn2, QB, tlo, slo, shi, wp);
    if (ball)
    {
        double rmax = hypot(rs, rt), h0 = fmax(rs, rt) / 10.0, rest;
        acb_t h, pt, L1, L2, D1, D2, u; mag_t M, Md, M3; arb_t lam;
        acb_init(h); acb_init(pt); acb_init(L1); acb_init(L2); acb_init(D1); acb_init(D2); acb_init(u); mag_init(M); mag_init(Md); mag_init(M3); arb_init(lam);
        if (rt >= rs) { arb_zero(acb_realref(h)); arb_set_d(acb_imagref(h), h0); } else { arb_set_d(acb_realref(h), h0); arb_zero(acb_imagref(h)); }
        acb_add(pt, sm, h, wp); zq_rot_sumy_f(L1, pt, F, phi, Bm, Bn, Bm2, Bn2, QB, tlo, slo, shi, wp);
        acb_add(pt, pt, h, wp); zq_rot_sumy_f(L2, pt, F, phi, Bm, Bn, Bm2, Bn2, QB, tlo, slo, shi, wp);
        /* D1 = (-3 L0 + 4 L1 - L2) / (2h), D2 = (L0 - 2 L1 + L2) / h^2 */
        acb_mul_si(D1, L0, -3, wp); acb_addmul_si(D1, L1, 4, wp); acb_sub(D1, D1, L2, wp); acb_div(D1, D1, h, wp); acb_mul_2exp_si(D1, D1, -1);
        acb_set(D2, L0); acb_submul_si(D2, L1, 2, wp); acb_add(D2, D2, L2, wp); acb_div(D2, D2, h, wp); acb_div(D2, D2, h, wp);
        /* M3 = kres |L^{(3)}| na S: suma 1 (a = s, p = -s, Q) + suma 2 (a = 1-s, p = s-1, Q*) / lam */
        if (!F->abc)
        {
            zq_rot_dboxk(M, 3, shi, tlo, lam2, phi, Bm, Bn, wp); zq_rot_dtailk(Md, 3, tlo, phi, shi - 1.0, lam2, Bm, Bn); mag_add(M3, M, Md);                       /* suma 1: xa = shi */
            zq_rot_dboxk(M, 3, 1.0 - slo, tlo, 1.0 / lam2, phi, Bm2, Bn2, wp); zq_rot_dtailk(Md, 3, tlo, phi, -slo, 1.0 / lam2, Bm2, Bn2); mag_add(M, M, Md);       /* suma 2: xa = 1 - slo */
        }
        else
        {
            double K, rho;
            zq_abc_krho(F, 0, &K, &rho);
            zq_rot_dboxk_abc(M, 3, shi, tlo, F, 0, phi, QB, wp); zq_rot_dtailk_abc(Md, 3, tlo, phi, shi - 1.0, K, rho, QB); mag_add(M3, M, Md);
            zq_abc_krho(F, 1, &K, &rho);
            zq_rot_dboxk_abc(M, 3, 1.0 - slo, tlo, F, 1, phi, QB, wp); zq_rot_dtailk_abc(Md, 3, tlo, phi, -slo, K, rho, QB); mag_add(M, M, Md);
        }
        zq_form_lam(lam, F, wp); arb_get_mag_lower(Md, lam); mag_div(M, M, Md); mag_add(M3, M3, M);
        /* u = S - m (prostokat wokol 0), L0 += D1 u + D2 u^2 / 2, reszta 0.26 M3 r^3 */
        acb_zero(u); mag_set_d(arb_radref(acb_realref(u)), rs); mag_set_d(arb_radref(acb_imagref(u)), rt);
        acb_mul(tmp, D1, u, wp); acb_add(L0, L0, tmp, wp);
        acb_mul(tmp, D2, u, wp); acb_mul(tmp, tmp, u, wp); acb_mul_2exp_si(tmp, tmp, -1); acb_add(L0, L0, tmp, wp);
        rest = rmax * rmax * rmax / 6.0 + rmax * h0 * h0 + (5.0 / 6.0) * rmax * rmax * h0;
        mag_set_d(Md, rest * 1.001); mag_mul(M3, M3, Md); acb_add_error_mag(L0, M3);
        if (getenv("ZQ_ROT_DEBUG")) printf("    [debug] kula r=%.2e h=%.2e: reszta Taylora %.3e, |D1|=%.3e |D2|=%.3e\n", rmax, h0, mag_get_d(M3),
                                            arf_get_d(arb_midref(acb_realref(D1)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_realref(D2)), ARF_RND_NEAR));
        acb_clear(h); acb_clear(pt); acb_clear(L1); acb_clear(L2); acb_clear(D1); acb_clear(D2); acb_clear(u); mag_clear(M); mag_clear(Md); mag_clear(M3); arb_clear(lam);
    }
    /* + e^{i phi (s-1)} / (lam (s-1)) - e^{i phi s} / s  (z kula s) */
    zq_form_lam(r, F, wp); acb_set_arb(lamc, r);
    acb_sub_ui(pb, s, 1, wp);
    arb_set_d(acb_realref(eiphi), phi); arb_zero(acb_imagref(eiphi)); acb_mul_onei(eiphi, eiphi); acb_exp(eiphi, eiphi, wp);
    acb_pow(tmp, eiphi, pb, wp); acb_div(tmp, tmp, pb, wp); acb_div(tmp, tmp, lamc, wp); acb_add(L0, L0, tmp, wp);
    acb_pow(tmp, eiphi, s, wp); acb_div(tmp, tmp, s, wp); acb_sub(L0, L0, tmp, wp);
    if (lam_out) acb_set(lam_out, L0);
    /* Z_Q = pi^s Lambda / Gamma(s) */
    arb_const_pi(r, wp); acb_set_arb(tmp, r); acb_pow(tmp, tmp, s, wp); acb_mul(L0, L0, tmp, wp);
    acb_gamma(tmp, s, wp); acb_div(res, L0, tmp, wp);
    acb_clear(L0); acb_clear(pb); acb_clear(sm); acb_clear(tmp); acb_clear(eiphi); acb_clear(lamc); arb_clear(r);
    return 1;
}
/* interfejs z 19.10.2026 (forma diagonalna) i nowy dla formy (a,b,c) */
static int
zq_rot_eval(acb_t res, acb_t lam_out, const acb_t s, double lam2, double delta, slong prec)
{
    zq_form_t F; zq_form_diag(&F, lam2);
    return zq_rot_eval_f(res, lam_out, s, &F, delta, prec);
}
static int
zq_rot_eval_abc(acb_t res, acb_t lam_out, const acb_t s, long a, long b, long c, double delta, slong prec)
{
    zq_form_t F;
    if (!zq_form_abc(&F, a, b, c)) { acb_indeterminate(res); if (lam_out) acb_indeterminate(lam_out); return 0; }
    return zq_rot_eval_f(res, lam_out, s, &F, delta, prec);
}
#endif

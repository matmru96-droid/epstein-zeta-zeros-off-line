/* zq_cert.c - Z3 (poziom 1): CERTYFIKOWANE zliczanie i lokalizacja zer Z_Q(s)
 * dla formy glownej m^2 + lam2 n^2 o fundamentalnym D = -4 lam2 (jedna klasa na
 * rodzaj), ewaluator: kod/zq_genus.h (Arb/FLINT, arytmetyka kulowa).
 *
 * Uzycie (WSL, z katalogu glownego projektu):
 *   kod/zq_cert D T [prec=64] [h_scan=0.05] [plik_kandydatow|-] [tryb [K k]]
 *   tryb: pelny (domyslny) | pasek | wznow | skan K k | cert K k | zlacz K | scal K
 *   (od 18.10.2026: punkt kontrolny out/zq_stan_D<D>_T<T>.bin i tryby rownolegle, opis przy
 *   save_state(); pakiet wznawialny: kod/uruchom_zq_czesci.sh T K D1 D2 ...)
 * Wyjscie: out/zq_cert_D<D>_T<T>.txt (podsumowanie) i ..._zeros.csv (zera).
 *
 * KONWENCJA (CLAUDE.md, Zasady badan; ULTRAPLAN 2.5 pkt 6): prostokat
 * R = [sigL, sigR] x [DELTA, T], sigR najmniejsze z {1.5,1.75,2,2.5,3} takie, ze
 * Z_Q(sigR) < 2 a_1 (a_1 = 2, dla D=-4: 4), sigL = 1 - sigR. Wtedy R zawiera
 * WSZYSTKIE zera z DELTA <= Im s <= T (dowod ponizej). N_tot = zera w R;
 * N_on = zera na Re s = 1/2 (zmiany znaku Lambda_Q(1/2+it), rzeczywistej);
 * N_off = N_tot - N_on; para (rho, 1 - rho~) = DWA zera; zera z Re s > 1 albo
 * < 0 wliczone (sa w R). Osobno: N_0 = zera w [sigL,sigR] x (-DELTA, DELTA)
 * (pasek przy osi rzeczywistej, z zerami rzeczywistymi).
 *
 * CERTYFIKAT (B par.4): wszystkie kroki ponizej sa rygorystyczne w sensie
 * arytmetyki kulowej Arb, przy zalozeniach matematycznych: (Z1) wzor rozkladu
 * rodzajowego (zq_genus.h; ZNANE, do sprawdzenia zrodla), (Z2) rownanie
 * funkcyjne Lambda_Q(s) = Lambda_Q(1-s) z Lambda_Q = (sqrt|D|/2pi)^s Gamma(s) Z_Q
 * (B par.1), (Z3) Z_Q(s~) = conj(Z_Q(s)) (wspolczynniki rzeczywiste).
 *
 *  1. Brak zer dla Re s >= sigR: |Z_Q(s) - a_1| <= sum_{n>=2} a_n n^-sigma
 *     = Z_Q(sigma) - a_1 < a_1 (Z_Q(sigma) malejace dla sigma > 1), wiec
 *     Z_Q(sigR + it) lezy w kole K = B(a_1, Z_Q(sigR) - a_1), 0 notin K.
 *     Z (Z2): brak zer dla Re s <= sigL, Im s > 0 (X(s) = (sqrt|D|/2pi)^(1-2s)
 *     Gamma(1-s)/Gamma(s) bez zer i biegunow poza osia rzeczywista).
 *  2. Bok prawy: obraz w K => zmiana argumentu = arg Z(sigR+iT) - arg Z(sigR+iD),
 *     argumenty glowne (K lezy w Re > 0).
 *  3. Bok lewy: Z_Q(sigL+it) = X(sigL+it) conj(Z_Q(sigR+it)) [(Z2),(Z3), sigL=1-sigR];
 *     ciagla galaz arg X na tym boku: Im[(1-2s) log(sqrt|D|/2pi) + lgamma(1-s)
 *     - lgamma(s)] (lgamma glowna galaz, ciagla poza (-inf,0]; s = sigL+it, t>0
 *     i 1-s = sigR-it nie dotykaja ciecia). Stad zmiana arg na boku lewym
 *     (z gory na dol) = [ImlgX(DELTA) - ImlgX(T)] + [arg Z(sigR+iT) - arg Z(sigR+iD)].
 *  4. Boki poziome (t = DELTA i t = T): adaptacyjne odcinki; na odcinku S
 *     liczona jest kula E = Z_Q(s_mid +/- r) (wejscie kulowe, propagacja Arb).
 *     Jesli 0 notin E, to obraz S lezy w E = B(c,rho), rho < |c|, czyli w sektorze
 *     o polowie kata alpha = arcsin(rho/|c|) < pi/2, wiec ciagla zmiana
 *     argumentu wzdluz S lezy w (-2 alpha, 2 alpha) subset (-pi, pi) i jest
 *     rowna argumentowi glownemu ilorazu Z(b)/Z(a) (liczonemu jako przedzial
 *     acb_arg; wymagany promien < 1/2, inaczej podzial). Jesli 0 in E: podzial
 *     odcinka na pol (do glebokosci MAXDEPTH).
 *  5. Winding W = suma/(2 pi) jako przedzial; wymagana jednoznaczna liczba
 *     calkowita w przedziale. Z zasady argumentu W = N_tot (brak biegunow w R).
 *  6. N_on: proby t_j (krok h) z rygorystycznym znakiem Re Lambda_Q(1/2+it_j)
 *     (kula bez zera; proby nieokreslone pomijane). Kazda zmiana znaku miedzy
 *     kolejnymi okreslonymi probami = nieparzysta liczba zer >= 1 w przedziale.
 *     Lambda_Q jest rzeczywista na prostej z (Z2),(Z3) (kontrola: Im w kuli ~0).
 *  7. Zera poza prosta: kandydaci (plik z PARI - niezalezna implementacja -
 *     oraz wlasny Newton z minimow |Z_Q(1/2+it)| bez zmiany znaku) dopracowani
 *     Newtonem; dla kazdego rho z Re rho > 1/2 pudelko [Re rho +/- eps] x
 *     [Im rho +/- eps] (eps zmniejszane 1e-5 -> 1e-10 az winding = 1; pudelko
 *     musi byc w R i nie dotykac prostej) - certyfikat "dokladnie jedno zero
 *     w prostokacie". Lustro 1 - conj(rho) certyfikowane osobnym pudelkiem.
 *  8. Zamkniecie: N_tot = (#zmian znaku) + (#certyfikowanych pudelek) =>
 *     kazdy przedzial zmiany znaku ma DOKLADNIE jedno zero, kazde zero poza
 *     prosta jest w pudelku, innych zer w R nie ma. Niezgodnosc => lokalizacja
 *     bloku (podzial [DELTA,T] na pol z rygorystycznym windingiem bloku),
 *     w bloku: Newton z siatki i ponowny scan znakow z krokiem h/20; jesli
 *     nadal niezgodnosc - blok raportowany jako NIEROZSTRZYGNIETY (wynik bez
 *     certyfikatu).
 *
 * Zera na prostej sa po scanie dopracowane bisekcja znaku (25 krokow) -
 * przedzial [t_lo, t_hi] o szerokosci h/2^25 zawierajacy (po zamknieciu
 * certyfikatu) dokladnie jedno zero.
 *
 * Kompilacja (WSL): gcc -O2 -w -o kod/zq_cert kod/zq_cert.c -lflint -lmpfr -lgmp -lm
 * M2 (19.10.2026): ZQ_SUR=<ziarno> [ZQ_SIGR=3] kod/zq_cert D T prec h - pelny  -> model surogatowy Z_sur
 * zamiast Z_Q (opis przy zq_sur_jet); pliki z przyrostkiem _sur<ziarno>.
 * M2' (28.10.2026, K6b, B par.5 (f)): ZQ_SUR2=<ziarno> [ZQ_SIGR=3] [ZQ_SUR2_TAU=<tau>: tylko test, np. 0] kod/zq_cert_m2b D T prec h - pelny
 * -> surogat zachowujacy szkielet Chowli-Selberga Z_sur'(s) = S(s) + exp(pi tau/2) B(s + i tau) (opis przy sur2_S_right); to samo
 * rusztowanie co tryb sur; pliki z przyrostkiem _sur2_<ziarno>. Binarka: kod/zq_cert_m2b (ta sama kompilacja co wyzej).
 * Kule w trybie sur2: Z(U) wprost, a gdy zawiera 0 - przeciete z forma sredniowartosciowa Z(m) + (s-m) Z'(U) (opis przy sur2_mvf); srodek o Re < 1/2 liczony
 * przez odbicie Z(s) = conj Z((1 - Re s) + i Im s) (opis przy zq_sur_jet); ZQ_SUR2_CENTR=0 i ZQ_SUR2_REFL=0 wylaczaja (tylko porownania).
 * Od 20.10.2026 (ULTRAPLAN par.10.4 (d)): STRAZNIK szerokich kul (FLINT 3.4 wiesza sie na kulach o promieniu Re >= ok. 0.5 przy
 * |Im s| > 1024; opis przy wide_ball; tryb sur zawsze, zwykly tryb tylko dla T > 1000; ZQ_GUARD=0|1, ZQ_GUARD_IM, ZQ_GUARD_R),
 * postep krokow 2-5 trybu sur co ZQ_SUR_PROG_S s (domyslnie 60) i kawalki poczatkowe boku pionowego ZQ_SUR_VCHUNK (domyslnie 0.0625).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "zq_genus.h"
#include "zq_rot.h"

static zq_genus_t Z;
static slong prec = 64;
static double DELTA = 0.05;
static double sigR = 2.0, sigL = -1.0, Tmax = 100.0, hstep = 0.05;
static long nevals = 0;
static int MAXDEPTH = 40;
static int a1 = 2;
static FILE *flog = NULL;
/* punkt kontrolny (18.10.2026): stan list zer zapisywany po kroku 6, po 7b i co save_every s
 * w kroku 7, zeby przebieg przezyl wylaczenie komputera; format w kod/zq_zrzut_stanu.py */
static char stan_fn[512] = "", stan_main[512] = "";
static time_t last_save = 0; static int save_every = 600;
/* linie pionowe kroku 7b (kandydaci z minimow |Z|); w trybie sur wiecej linii, bo sigR = 3 */
static double sgs[9] = {0.55, 0.7, 0.85, 1.0, 1.2, 1.5, 1.9, 2.3, 2.7}; static int nsgs = 5;

#define LOG(...) do { printf(__VA_ARGS__); if (flog) { fprintf(flog, __VA_ARGS__); fflush(flog); } fflush(stdout); } while (0)

/* ---------- M2: model surogatowy (B par.5, protokol 15.10.2026; implementacja 19.10.2026) ----------
 * ZQ_SUR=<ziarno> w srodowisku: zamiast Z_Q liczona jest
 *   Z_sur(s) = (w/h) sum_k exp(pi tau_k/2) Lambda_k(s + i tau_k),
 *   Lambda_k(w) = (sqrt|D|/2pi)^w Gamma(w) L(w,chi_{d1,k}) L(w,chi_{d2,k})  (ukonczona skladowa rodzajowa),
 *   tau_k niezalezne, jednostajne w [20,50] (splitmix64 z ziarna; wartosci w dzienniku).
 * Zalozenia (jak (Z2),(Z3) dla Z_Q, tu dla kazdej skladowej osobno): Lambda_k(1-w) = Lambda_k(w),
 * Lambda_k(conj w) = conj Lambda_k(w); stad Z_sur rzeczywista na Re s = 1/2 (kontrola: Im w kuli ~0,
 * licznik n_im_bad) i Z_sur(1 - conj s) = conj Z_sur(s). Roznice wobec Z_Q:
 *  (1) brak dowodu braku zer dla Re s >= sigR: prostokat [1-sigR, sigR] x [DELTA, T] (sigR = ZQ_SIGR,
 *      domyslnie 3) jest KONWENCJA zliczania, zera poza nim nie sa liczone (zera typu Davenporta-Heilbronna
 *      z Re s > 1 wewnatrz prostokata SA liczone i wypisane osobno);
 *  (2) boki pionowe: prawy z enklozur (seg_arg, kawalki poczatkowe 1/16; do 20.10.2026 0.5), lewy = prawy (symetria conj);
 *  (3) znak na prostej z Re Z_sur (bez czynnika Gamma); (4) pasek przy osi: bez bieguna s = 1 i zer trywialnych.
 * Pliki: out/zq_cert_D<D>_T<T>_sur<ziarno>.txt, ..._zeros.csv, stan out/zq_stan_..._sur<ziarno>.bin (tryby
 * pelny/wznow/skan/cert/scal dzialaja jak dla Z_Q). */
/* formy niewymierne (19.10.2026): argv[1] = r<lam2>, np. r1.4142135623730951 - forma m^2 + lam2 n^2 zdefiniowana
 * przez double lam2, ewaluator kod/zq_rot.h (theta z obroconym konturem, delta = ZQ_ROT_DELTA, domyslnie 0.1),
 * D := -4 lam2 (rzeczywiste) w czynniku Gamma i rownaniu funkcyjnym (te same wzory co dla form rodzajowych:
 * xi(s) = (sqrt|D|/2pi)^s Gamma(s) Z_Q(s), xi(s) = xi(1-s)); pochodna do Newtona z ilorazu roznicowego. */
/* formy (a,b,c) (20.10.2026 III, P8): argv[1] = q<a>_<b>_<c>, np. q1_1_6 (D = -23) - forma glowna a m^2 + b m n + c n^2,
 * ten sam ewaluator (zq_rot_eval_f z zq_form_t: elipsa Q <= Q_B, ogon z lematu o punktach siatki, forma dualna
 * (4/|D|)(c m^2 - b m n + a n^2), lam = sqrt|D|/2); wymagane a = 1, |b| <= 1, c >= 2 (wtedy Q_min = 1, a_1 = r_Q(1) = 2,
 * krok 1 bez zmian); pliki out/zq_cert_Dq<a>_<b>_<c>_T<T>... Rownanie funkcyjne (Z2) dla dowolnej formy binarnej:
 * Lambda_Q(s) = Lambda_Q(1-s) z Lambda_Q = (sqrt|D|/2pi)^s Gamma(s) Z_Q (forma dualna jest rownowazna Q, ZNANE). */
static int irr = 0; static double lam2_irr = 0.0, rot_delta = 0.1; static char Dstr[64] = "";
static zq_form_t form_rot;   /* forma dla zq_rot.h: diagonalna (r<lam2>) albo (a,b,c) (q<a>_<b>_<c>) */
static void sqrtD_arb(arb_t c, slong wp)
{
    if (irr && form_rot.abc) { arb_set_si(c, form_rot.absD); arb_sqrt(c, c, wp); }           /* sqrt|D|, |D| = 4ac - b^2 */
    else if (irr) { arb_set_d(c, lam2_irr); arb_sqrt(c, c, wp); arb_mul_2exp_si(c, c, 1); }   /* sqrt|D| = 2 lam */
    else { arb_set_si(c, -Z.D); arb_sqrt(c, c, wp); }
}
static void zq_irr_eval(acb_t f, const acb_t s)
{   /* Z_Q(conj s) = conj Z_Q(s): dla Im s < 0 liczymy w sprzezeniu (zq_rot zaklada t >= 0 w doborze obrotu) */
    if (arf_sgn(arb_midref(acb_imagref(s))) < 0) { acb_t cs; acb_init(cs); acb_conj(cs, s); zq_rot_eval_f(f, NULL, cs, &form_rot, rot_delta, prec); acb_conj(f, f); acb_clear(cs); }
    else zq_rot_eval_f(f, NULL, s, &form_rot, rot_delta, prec);
}
static int sur = 0; static long sur_seed = 0; static double tau[ZQ_MAXP]; static char sfx[40] = "";
static int sur2 = 0; static int sur2_test = 0; static double sur2_tau = 0.0;   /* M2' (K6b, 28.10.2026): opis przy sur2_S_right; sur2 => sur */
static unsigned long long sm_x = 0;
static double sm_next(void)
{
    unsigned long long z = (sm_x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31;
    return (double) (z >> 11) * (1.0 / 9007199254740992.0);
}
/* ---------- STRAZNIK szerokich kul i postep krokow 2-5 (20.10.2026, ULTRAPLAN par.10.4 (d)) ----------
 * PRZYCZYNA zawieszenia krokow 2-5 trybu sur (-20, -40, -84, T = 10^3: 7 h bez wypisu): FLINT 3.4.0, acb_dirichlet_zeta_jet
 * i acb_dirichlet_l_jet, dla wejscia z kula o promieniu w kierunku Re s >= ok. 0.4-0.55 przy |Im s| > 1024 licza sie
 * praktycznie bez konca (caly czas w acb_dirichlet_powsum_smooth i arytmetyce arf/mag; pomiar: kod/zq_sur_koszt.c, tryb D;
 * t = 1100: promien 0.5 w 1 ms, 0.55 bez konca; t = 10^4: 0.3 szybko, 0.4 bez konca; promien w kierunku Im s dowolny).
 * Pierwsze enklozury bokow poziomych maja promien (sigR - sigL)/2 = 2.5 (sur) albo 1.5 (zwykly tryb), a w trybie sur
 * Im(s + i tau_k) = t + tau_k > 1024 juz dla t > 1000 - tau_k; w zwyklym trybie to samo grozi dla T > 1024.
 * STRAZNIK: wejscie z promieniem Re > guard_r i |Im s| > guard_im daje kule NIEOKRESLONA (srodek 0, promien inf, zawiera 0),
 * wiec seg_arg dzieli odcinek (strata zerowa: przy |Im| >= 100 kule o promieniu Re >= 0.08 maja wzgledny promien wyniku >= 2^5,
 * czyli i tak zawieraja 0 - pomiar kod/zq_sur_koszt.c, tryb D).
 * Aktywny: tryb sur zawsze, zwykly tryb tylko dla T > 1000 (przebiegi T <= 1000 bez zmian, bit w bit).
 * Srodowisko: ZQ_GUARD=0|1 (wymuszenie), ZQ_GUARD_IM (domyslnie 200), ZQ_GUARD_R (domyslnie 0.15). */
static int guard_on = 0; static double guard_im = 200.0, guard_r = 0.15; static long guard_hits = 0;
static int
wide_ball(const acb_t s)
{
    double rre = mag_get_d(arb_radref(acb_realref(s)));
    double im = fabs(arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR));
    return rre > guard_r && im > guard_im;
}
static void
guard_indet(acb_ptr res, slong len)
{
    slong i;
    for (i = 0; i < len; i++)
    {
        acb_zero(res + i);
        mag_inf(arb_radref(acb_realref(res + i))); mag_inf(arb_radref(acb_imagref(res + i)));
    }
    guard_hits++;
}
/* postep i liczniki bokow (tylko tryb sur): wypis co sur_prog_s s (domyslnie 60) z nazwa boku, polozeniem, liczba enklozur,
 * podzialow, najmniejszym krokiem; podsumowanie boku po zakonczeniu (w resolve tylko boki > 3 s) */
static long sur_nenc = 0, sur_nspl = 0; static double sur_minstep = 1e300; static int sur_maxdepth = 0, sur_verbose = 0;
static time_t sur_tprog = 0, sur_tside = 0, run_t0 = 0; static int sur_prog_s = 60; static char sur_side[96] = "";
static long sur_enc0 = 0, sur_spl0 = 0; static double sur_vchunk = 0.0625;
static void
sur_side_begin(const char *fmt, double val)
{
    sprintf(sur_side, fmt, val); sur_tside = sur_tprog = time(NULL); sur_enc0 = sur_nenc; sur_spl0 = sur_nspl;
    sur_minstep = 1e300; sur_maxdepth = 0;
}
static void
sur_side_end(int ok)
{
    if (!sur_side[0]) return;
    if (sur_verbose || time(NULL) - sur_tside >= 3)
        LOG("# [sur] %s: %s, enklozur %ld, podzialow %ld, najmniejszy krok %.2e, czas %lds (od startu %lds)\n", sur_side, ok ? "ok" : "NIEROZSTRZYGNIETE",
            sur_nenc - sur_enc0, sur_nspl - sur_spl0, sur_minstep, (long) (time(NULL) - sur_tside), (long) (time(NULL) - run_t0));
    sur_side[0] = 0;
}
static void
sur_tick(int horiz, double fixed, double mid)
{
    sur_nenc++;
    if (sur_side[0] && time(NULL) - sur_tprog >= sur_prog_s)
    {
        sur_tprog = time(NULL);
        LOG("# [sur postep] %s: %s = %.6f (stala %s = %g), enklozur %ld, podzialow %ld, najmniejszy krok %.2e, czas boku %lds, od startu %lds\n",
            sur_side, horiz ? "sigma" : "t", mid, horiz ? "t" : "sigma", fixed, sur_nenc - sur_enc0, sur_nspl - sur_spl0, sur_minstep,
            (long) (sur_tprog - sur_tside), (long) (sur_tprog - run_t0));
    }
}
static void
sur_split(double len, int depth)
{
    sur_nspl++;
    if (len < sur_minstep) sur_minstep = len;
    if (depth + 1 > sur_maxdepth) sur_maxdepth = depth + 1;
}

/* ---------- M2' (K6b, 28.10.2026): surogat zachowujacy szkielet Chowli-Selberga, B par.5 (f) ----------
 * ZQ_SUR2=<ziarno> w srodowisku:  Z_sur'(s) := S(s) + exp(pi tau/2) B(s + i tau),   S(s) := T(s) + T(1-s),
 *   T(s) := 2 c^s Gamma(s) zeta(2s),  c = sqrt|D|/2pi,  B(w) := Lambda_Q(w) - S(w),  Lambda_Q(w) = c^w Gamma(w) Z_Q(w),
 * jedno tau na losowanie, jednostajne w [20,50] (splitmix64 z mieszanego ziarna, main; wartosc w dzienniku; ZQ_SUR2_TAU=<tau> nadpisuje: TEST).
 * Rownowaznie: Z_sur' = [wynik trybu sur przy WSZYSTKICH tau_k = tau, czyli exp(pi tau/2) Lambda_Q(s + i tau)] + S(s) - exp(pi tau/2) S(s + i tau);
 * tak jest liczone (korekta na koncu zq_sur_jet, tylko gdy sur2). T(conj s) = conj T(s), S(1-s) = S(s), Lambda_Q(1-w) = Lambda_Q(w),
 * Lambda_Q(conj w) = conj Lambda_Q(w) => Z_sur'(1 - conj s) = conj Z_sur'(s) i Z_sur' jest rzeczywista na Re s = 1/2: cala maszyneria trybu sur
 * (prostokat [1-sigR, sigR] x [DELTA, T], prawy bok z enklozur, lewy z symetrii, znak z Re Z bez czynnika Gamma) dziala bez zmian. Dla tau = 0
 * Z_sur' = Lambda_Q (kontrola implementacji: ZQ_SUR2_TAU=0).
 * EWALUACJA S i S' (kule acb; bez ilorazu zeta'/zeta, bo zeta(2s-1) znika na Re s = 3/4): T(s) wprost,
 *   T'(s) = 2 c^s Gamma(s) [(ln c + psi(s)) zeta(2s) + 2 zeta'(2s)];
 * T(1-s) w postaci (rownanie funkcyjne zeta i wzor odbicia Gamma; sprawdzone w mpmath do 2e-32)
 *   F(s) := 4 pi c^(1-s) (2 pi)^(1-2s) Gamma(2s-1) zeta(2s-1) / Gamma(s) = T(1-s),
 *   F'(s) = F(s) [-ln c - 2 ln 2pi + 2 psi(2s-1) - psi(s)] + 4 pi c^(1-s) (2 pi)^(1-2s) Gamma(2s-1) 2 zeta'(2s-1) / Gamma(s).
 * Dla Re s > 1/2 forma F nie ma osobliwosci usuwalnych w s = 2, 3, ... (T(1-s) wprost: Gamma(1-s) zeta(2-2s) = "nieskonczonosc razy 0",
 * a prawy bok paska przy osi, Re s = sigR = 3, przechodzi przez s = 3). Osobliwosci S w pasku [-2.1,3] x [-0.05,0.05]: biegun s = 0 (S ~ -1/s)
 * i s = 1 (S ~ 1/(s-1)); biegun s = 1/2 znosi sie analitycznie (T(s) + T(1-s)), w arytmetyce kul nie - dlatego dla srodka kuli o Re s < 1/2
 * liczone jest S(s) = S(1-s), S'(s) = -S'(1-s). Brzegi paska i prostokata nie przechodza przez bieguny (|Im s| >= DELTA = 0.05 na bokach poziomych).
 * Z_sur' ma w pasku DWA bieguny (s = 0, 1; B(s + i tau) jest calkowita) i nie ma zer trywialnych: N_0 = winding + 2.
 * Straznik szerokich kul: zeta(2s) i zeta(2s-1) licza sie na kuli o PODWOJONYM promieniu, wiec w trybie sur2 prog ZQ_GUARD_R dotyczy 2 * promien. */
static int
wide_ball2(const acb_t s)
{
    double rre = 2.0 * mag_get_d(arb_radref(acb_realref(s)));
    double im = fabs(arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR));
    return rre > guard_r && im > guard_im;
}
static void
sur2_fix_indet(acb_ptr res, slong len)
{   /* wynik nieskonczony albo NaN (kula na biegunie, szeroka kula) -> kula nieokreslona o srodku 0, jak guard_indet (bez licznika) */
    slong i;
    for (i = 0; i < len; i++)
        if (!acb_is_finite(res + i))
        {
            acb_zero(res + i);
            mag_inf(arb_radref(acb_realref(res + i))); mag_inf(arb_radref(acb_imagref(res + i)));
        }
}
/* S(s), S'(s) (len = 2) dla srodka kuli o Re >= 1/2 */
static void
sur2_S_right(acb_ptr res, const acb_t s, slong len)
{
    acb_ptr z1 = _acb_vec_init(2), z2 = _acb_vec_init(2);
    acb_t u, g, pw, ps, t0, pf, tmp, tmp2; arb_t cb, lc, l2p, k1, k2, e;
    acb_init(u); acb_init(g); acb_init(pw); acb_init(ps); acb_init(t0); acb_init(pf); acb_init(tmp); acb_init(tmp2);
    arb_init(cb); arb_init(lc); arb_init(l2p); arb_init(k1); arb_init(k2); arb_init(e);
    sqrtD_arb(cb, prec); arb_const_pi(e, prec); arb_mul_2exp_si(e, e, 1);             /* e = 2 pi */
    arb_log(l2p, e, prec); arb_div(cb, cb, e, prec); arb_log(lc, cb, prec);             /* ln 2pi, c = sqrt|D|/2pi, ln c */
    /* T(s) = 2 c^s Gamma(s) zeta(2s) i T'(s) */
    acb_mul_2exp_si(u, s, 1);
    acb_dirichlet_zeta_jet(z1, u, 0, len, prec);                                        /* zeta(2s), zeta'(2s) */
    acb_gamma(g, s, prec);
    acb_set_arb(pw, cb); acb_pow(pw, pw, s, prec);                                      /* c^s */
    acb_mul(t0, pw, g, prec); acb_mul_2exp_si(t0, t0, 1);                               /* 2 c^s Gamma(s) */
    acb_mul(res, t0, z1, prec);
    if (len == 2)
    {
        acb_digamma(ps, s, prec); acb_add_arb(ps, ps, lc, prec);                        /* ln c + psi(s) */
        acb_mul(tmp, ps, z1, prec); acb_mul_2exp_si(tmp2, z1 + 1, 1); acb_add(tmp, tmp, tmp2, prec);
        acb_mul(res + 1, t0, tmp, prec);
    }
    /* F(s) = T(1-s) i F'(s) */
    acb_mul_2exp_si(u, s, 1); acb_sub_ui(u, u, 1, prec);                                /* u = 2s - 1 */
    acb_dirichlet_zeta_jet(z2, u, 0, len, prec);                                        /* zeta(2s-1), zeta'(2s-1) */
    acb_gamma(g, u, prec); acb_rgamma(t0, s, prec); acb_mul(g, g, t0, prec);            /* Gamma(2s-1) / Gamma(s) */
    arb_add(k1, lc, l2p, prec); arb_add(k2, k1, l2p, prec);                             /* k1 = ln c + ln 2pi, k2 = ln c + 2 ln 2pi */
    acb_mul_arb(pf, s, k2, prec); acb_neg(pf, pf); acb_add_arb(pf, pf, k1, prec);       /* (1-s) ln c + (1-2s) ln 2pi */
    acb_exp(pf, pf, prec);
    arb_const_pi(e, prec); arb_mul_2exp_si(e, e, 2); acb_mul_arb(pf, pf, e, prec);      /* 4 pi c^(1-s) (2 pi)^(1-2s) */
    acb_mul(g, g, pf, prec);                                                            /* g = 4 pi c^(1-s) (2 pi)^(1-2s) Gamma(2s-1) / Gamma(s) */
    acb_mul(tmp, g, z2, prec); acb_add(res, res, tmp, prec);
    if (len == 2)
    {   /* F' = g { [-(ln c + 2 ln 2pi) + 2 psi(2s-1) - psi(s)] zeta(2s-1) + 2 zeta'(2s-1) } */
        acb_digamma(ps, u, prec); acb_mul_2exp_si(ps, ps, 1);
        acb_digamma(t0, s, prec); acb_sub(ps, ps, t0, prec); acb_sub_arb(ps, ps, k2, prec);
        acb_mul(ps, ps, z2, prec); acb_mul_2exp_si(tmp2, z2 + 1, 1); acb_add(ps, ps, tmp2, prec);
        acb_mul(ps, ps, g, prec); acb_add(res + 1, res + 1, ps, prec);
    }
    _acb_vec_clear(z1, 2); _acb_vec_clear(z2, 2);
    acb_clear(u); acb_clear(g); acb_clear(pw); acb_clear(ps); acb_clear(t0); acb_clear(pf); acb_clear(tmp); acb_clear(tmp2);
    arb_clear(cb); arb_clear(lc); arb_clear(l2p); arb_clear(k1); arb_clear(k2); arb_clear(e);
}
/* S(s), S'(s) dla dowolnej kuli: srodek o Re >= 1/2 wprost, inaczej z S(s) = S(1-s), S'(s) = -S'(1-s) */
static void
sur2_S(acb_ptr res, const acb_t s, slong len)
{
    if (arf_cmp_2exp_si(arb_midref(acb_realref(s)), -1) >= 0) sur2_S_right(res, s, len);
    else
    {
        acb_t u; acb_init(u);
        acb_sub_ui(u, s, 1, prec + 64); acb_neg(u, u);                                  /* 1 - s (dokladnie dla punktow typu double) */
        sur2_S_right(res, u, len);
        if (len == 2) acb_neg(res + 1, res + 1);
        acb_clear(u);
    }
    sur2_fix_indet(res, len);
}

/* res[0] = Z_sur(s), res[1] = Z_sur'(s) gdy len = 2 */
static void
zq_sur_jet_raw(acb_ptr res, const acb_t s, slong len)
{
    acb_ptr a, b;
    acb_t w, g, base, lam, tmp, c; arb_t lb, e, e2; int k;
    if (guard_on && (wide_ball(s) || (sur2 && wide_ball2(s)))) { guard_indet(res, len); return; }      /* straznik szerokich kul (opis wyzej) */
    a = _acb_vec_init(2); b = _acb_vec_init(2);
    acb_init(w); acb_init(g); acb_init(base); acb_init(lam); acb_init(tmp); acb_init(c); arb_init(lb); arb_init(e); arb_init(e2);
    sqrtD_arb(lb, prec); arb_const_pi(e, prec); arb_mul_2exp_si(e, e, 1); arb_div(lb, lb, e, prec);
    _acb_vec_zero(res, len);
    for (k = 0; k < Z.npairs; k++)
    {
        acb_set(w, s); arb_set_d(e, tau[k]); arb_add(acb_imagref(w), acb_imagref(w), e, prec);
        if (Z.d1[k] == 1) acb_dirichlet_zeta_jet(a, w, 0, len, prec);
        else acb_dirichlet_l_jet(a, w, Z.G1[k], Z.c1[k], 0, len, prec);
        acb_dirichlet_l_jet(b, w, Z.G2[k], Z.c2[k], 0, len, prec);
        acb_gamma(g, w, prec);
        acb_set_arb(base, lb); acb_pow(base, base, w, prec);
        acb_mul(lam, base, g, prec);                                   /* B^w Gamma(w) */
        arb_set_d(e2, 0.5 * tau[k]); arb_const_pi(e, prec); arb_mul(e, e, e2, prec); arb_exp(e, e, prec);
        acb_mul_arb(lam, lam, e, prec);                                /* exp(pi tau_k / 2) */
        acb_mul(tmp, a, b, prec); acb_mul(tmp, tmp, lam, prec); acb_add(res, res, tmp, prec);
        if (len == 2)
        {   /* d/dw [lam a b] = lam [(log B + psi(w)) a b + a' b + a b'] */
            acb_digamma(c, w, prec); arb_log(e, lb, prec); acb_add_arb(c, c, e, prec);
            acb_mul(tmp, a, b, prec); acb_mul(tmp, tmp, c, prec);
            acb_addmul(tmp, a + 1, b, prec); acb_addmul(tmp, a, b + 1, prec);
            acb_mul(tmp, tmp, lam, prec); acb_add(res + 1, res + 1, tmp, prec);
        }
    }
    acb_mul_si(res, res, Z.w, prec); acb_div_si(res, res, Z.npairs, prec);
    if (len == 2) { acb_mul_si(res + 1, res + 1, Z.w, prec); acb_div_si(res + 1, res + 1, Z.npairs, prec); }
    if (sur2)
    {   /* M2' (K6b, opis wyzej): petla dala exp(pi tau/2) Lambda_Q(s + i tau) (wszystkie tau_k = tau); Z_sur' = to + S(s) - exp(pi tau/2) S(s + i tau) */
        acb_ptr s0 = _acb_vec_init(2), s1 = _acb_vec_init(2); slong i;
        sur2_S(s0, s, len);
        acb_set(w, s); arb_set_d(e, sur2_tau); arb_add(acb_imagref(w), acb_imagref(w), e, prec);   /* to samo w co w petli */
        sur2_S(s1, w, len);
        arb_set_d(e2, 0.5 * sur2_tau); arb_const_pi(e, prec); arb_mul(e, e, e2, prec); arb_exp(e, e, prec);   /* exp(pi tau/2) */
        for (i = 0; i < len; i++)
        {
            acb_mul_arb(s1 + i, s1 + i, e, prec);
            acb_add(res + i, res + i, s0 + i, prec); acb_sub(res + i, res + i, s1 + i, prec);
        }
        sur2_fix_indet(res, len);
        _acb_vec_clear(s0, 2); _acb_vec_clear(s1, 2);
    }
    _acb_vec_clear(a, 2); _acb_vec_clear(b, 2);
    acb_clear(w); acb_clear(g); acb_clear(base); acb_clear(lam); acb_clear(tmp); acb_clear(c); arb_clear(lb); arb_clear(e); arb_clear(e2);
}

/* M2' (K6b): FORMA SREDNIOWARTOSCIOWA dla kul w trybie sur2 (len = 1). Z_sur' = S + [exp(pi tau/2) Lambda_Q(. + i tau) - exp(pi tau/2) S(. + i tau)] jest
 * roznica skladnikow wielokrotnie wiekszych od wyniku (blisko osi rzeczywistej, sigma = 3, t = 0.05: |E|/|Z| ~ 10^2), a promienie kul acb dodaja sie bez
 * korelacji, wiec kula o promieniu r daje promien ~ r |E'| (z nadmiarem kul FLINT) zamiast r |Z'|; w trybie sur promien Z_sur = promien samego skladnika.
 * Pomiar (D = -20, T = 100, seed 1): bez tej formy kroki 2-5 trwaly 4.3 razy dluzej niz w trybie sur (zwlaszcza certyfikacja pudelek i prawy bok).
 * Rygorystycznie: dla prostokata U (kula acb) ze srodkiem m i funkcji analitycznej Z w otoczeniu U (U wypukly):
 *   Z(s) = Z(m) + (s - m) int_0^1 Z'(m + t (s - m)) dt  in  Z(m) + (s - m) Z'(U),
 * gdzie Z(m) to wartosc w srodku (punkt dokladny), Z'(U) kula z wywolania jet na calej kuli, s - m = kula ze srodkiem 0 i promieniami U. Trzy kresy Z(U):
 * wprost (len = 1), z tego samego wywolania jet (len = 2) i srednio-wartosciowy - przecinane (kresy musza sie przecinac; rozlaczne = blad, zwracana kula
 * nieokreslona i licznik sur2_cn_disjoint). Wywolujacy (seg_arg) potrzebuje tylko 0 notin Z(U): forma srednio-wartosciowa jest liczona WYLACZNIE wtedy,
 * gdy kula wprost jest skonczona i zawiera 0 (koszt ok. 10 razy wiekszy: punkt + kula z pochodna). Punkty dokladne i tryby inne niz sur2: bez zmian
 * (zq_sur_jet_raw). Wylaczenie do porownan: ZQ_SUR2_CENTR=0. */
static int sur2_centered = 1; static long sur2_cn = 0, sur2_cn_disjoint = 0, sur2_cn_plain = 0, sur2_cn_gain = 0;
static int
sur2_isect(acb_t z, const acb_t a, const acb_t b)
{   /* przeciecie dwoch prostokatow acb (dopuszczalne z == a): 1 gdy niepuste */
    arb_t x, y; int ok;
    arb_init(x); arb_init(y);
    ok = arb_intersection(x, acb_realref(a), acb_realref(b), prec) && arb_intersection(y, acb_imagref(a), acb_imagref(b), prec);
    if (ok) { arb_swap(acb_realref(z), x); arb_swap(acb_imagref(z), y); }
    arb_clear(x); arb_clear(y);
    return ok;
}
/* res := plain (kula wprost, len = 1) przeciete z Z(U) z wywolania jet i z forma srednio-wartosciowa; plain moze byc tym samym obiektem co res */
static void
sur2_mvf(acb_ptr res, const acb_t s, const acb_t plain)
{
    acb_t m, h, t, u; acb_ptr zm = _acb_vec_init(2), zb = _acb_vec_init(2); int ok;
    acb_init(m); acb_init(h); acb_init(t); acb_init(u);
    acb_get_mid(m, s);
    zq_sur_jet_raw(zm, m, 1);                                 /* Z(m): punkt dokladny */
    zq_sur_jet_raw(zb, s, 2);                                 /* zb[0] = Z(U), zb[1] = Z'(U) */
    acb_sub(h, s, m, prec);                                   /* s - m: srodek 0, promienie jak w s */
    acb_mul(t, h, zb + 1, prec); acb_add(t, t, zm, prec);
    sur2_fix_indet(t, 1);
    ok = sur2_isect(u, plain, zb) && sur2_isect(u, u, t);
    if (ok) acb_set(res, u);
    else { sur2_cn_disjoint++; _acb_vec_zero(res, 1); mag_inf(arb_radref(acb_realref(res))); mag_inf(arb_radref(acb_imagref(res))); }
    sur2_fix_indet(res, 1);
    sur2_cn++; if (!acb_contains_zero(res)) sur2_cn_gain++;
    _acb_vec_clear(zm, 2); _acb_vec_clear(zb, 2); acb_clear(m); acb_clear(h); acb_clear(t); acb_clear(u);
}
/* M2' (K6b): ODBICIE dla srodka kuli o Re < 1/2. Z_sur'(1 - conj s) = conj Z_sur'(s), a 1 - conj s = (1 - Re s) + i Im s (Im bez zmiany), wiec
 *   Z_sur'(s) = conj Z_sur'((1 - Re s) + i Im s),   Z_sur''(s) = - conj Z_sur''((1 - Re s) + i Im s),
 * i kula U z Re < 1/2 jest liczona jako sprzezenie wyniku dla kuli odbitej (te same promienie). Powod: dla Re w < 0 FLINT liczy L(w, chi) z rownania
 * funkcyjnego i zwraca kule 10-20 razy szersze (wzgledem rzeczywistej zmiennosci) niz dla Re w > 1 (szereg Dirichleta); w sur2 skladniki E i S(s + i tau) sa
 * 10^2-10^3 razy wieksze od wyniku, wiec lewa polowa boku dolnego (sigma w [-2, 1/2], t = 0.05) kosztowala dla -148 godziny. Ta sama symetria, na ktorej
 * opiera sie lewy bok prostokata (vertical_sides) i S(s) = S(1-s); sprawdzana numerycznie przez porownanie zq_sur_jet_raw z odbiciem (test_sur2).
 * Wylaczenie do porownan: ZQ_SUR2_REFL=0. */
static int sur2_refl = 1; static long sur2_nrefl = 0;
static void
zq_sur_jet(acb_ptr res, const acb_t s, slong len)
{
    if (sur2 && sur2_refl && arf_cmp_2exp_si(arb_midref(acb_realref(s)), -1) < 0)
    {
        acb_t u; acb_ptr r = _acb_vec_init(2);
        acb_init(u);
        arb_sub_ui(acb_realref(u), acb_realref(s), 1, prec + 64); arb_neg(acb_realref(u), acb_realref(u));      /* 1 - Re s (dokladnie dla punktow typu double) */
        arb_set(acb_imagref(u), acb_imagref(s));
        zq_sur_jet(r, u, len);                                /* srodek u ma Re > 1/2: bez dalszego odbicia */
        acb_conj(res, r);
        if (len == 2) { acb_conj(res + 1, r + 1); acb_neg(res + 1, res + 1); }
        sur2_nrefl++;
        acb_clear(u); _acb_vec_clear(r, 2);
        return;
    }
    if (sur2 && sur2_centered && len == 1 && !acb_is_exact(s))
    {
        acb_t p; acb_init(p);
        zq_sur_jet_raw(p, s, 1);                              /* Z(U) wprost */
        if (!acb_contains_zero(p) || !acb_is_finite(p)) { if (!acb_contains_zero(p)) sur2_cn_plain++; acb_set(res, p); }
        else sur2_mvf(res, s, p);
        acb_clear(p);
        return;
    }
    zq_sur_jet_raw(res, s, len);
}

/* ---------- ewaluacje ---------- */
static void Zpt(acb_t f, double sg, double t)
{
    acb_t s; acb_init(s); acb_set_d_d(s, sg, t);
    if (irr) zq_irr_eval(f, s); else if (sur) zq_sur_jet(f, s, 1); else zq_genus_eval(f, &Z, s, prec);
    nevals++; acb_clear(s);
}
static void Zacb(acb_t f, const acb_t s)
{
    if (irr) zq_irr_eval(f, s);
    else if (sur) zq_sur_jet(f, s, 1);
    else if (guard_on && wide_ball(s)) guard_indet(f, 1);         /* zwykly tryb, T > 1000: straznik szerokich kul */
    else zq_genus_eval(f, &Z, s, prec);
    nevals++;
}

/* ---------- odcinek brzegu: zmiana argumentu (krok 4) ---------- */
static int
seg_arg(arb_t dtot, int horiz, double fixed, double a, const acb_t fa, double b, const acb_t fb, int depth)
{
    acb_t s, f, q, fm; arb_t ang; int ok = 1;
    double mid = 0.5 * (a + b), r = 0.5 * fabs(b - a);
    acb_init(s); acb_init(f); acb_init(q); acb_init(fm); arb_init(ang);
    if (horiz) { acb_set_d_d(s, mid, fixed); mag_set_d(arb_radref(acb_realref(s)), r); }
    else       { acb_set_d_d(s, fixed, mid); mag_set_d(arb_radref(acb_imagref(s)), r); }
    Zacb(f, s);
    if (sur) sur_tick(horiz, fixed, mid);
    if (!acb_contains_zero(f) && !acb_contains_zero(fa) && !acb_contains_zero(fb))
    {
        acb_div(q, fb, fa, prec);
        acb_arg(ang, q, prec);
        if (mag_cmp_2exp_si(arb_radref(ang), -1) < 0)
        {
            arb_add(dtot, dtot, ang, prec);
            goto done;
        }
    }
    if (depth >= MAXDEPTH)
    {
        if (sur) LOG("# [sur] seg_arg: limit glebokosci podzialu %d na odcinku %s = %.17g, %s w [%.17g, %.17g] (dlugosc %.2e): kula nadal zawiera 0 - NIEROZSTRZYGNIETE (zero na boku lub tuz przy nim? sprobowac inna wartosc ZQ_SIGR)\n",
                     depth, horiz ? "t" : "sigma", fixed, horiz ? "sigma" : "t", a, b, fabs(b - a));
        ok = 0; goto done;
    }
    if (sur) sur_split(fabs(b - a), depth);
    if (horiz) Zpt(fm, mid, fixed); else Zpt(fm, fixed, mid);
    ok = seg_arg(dtot, horiz, fixed, a, fa, mid, fm, depth + 1);
    if (ok) ok = seg_arg(dtot, horiz, fixed, mid, fm, b, fb, depth + 1);
done:
    acb_clear(s); acb_clear(f); acb_clear(q); acb_clear(fm); arb_clear(ang);
    return ok;
}

/* jednoznaczna liczba calkowita w przedziale x */
static int
arb_unique_int(long *n, const arb_t x)
{
    arf_t lo, hi; double dlo, dhi; long nlo, nhi;
    arf_init(lo); arf_init(hi);
    arb_get_interval_arf(lo, hi, x, 53);
    dlo = arf_get_d(lo, ARF_RND_FLOOR); dhi = arf_get_d(hi, ARF_RND_CEIL);
    arf_clear(lo); arf_clear(hi);
    nlo = (long) ceil(dlo); nhi = (long) floor(dhi);
    if (nlo != nhi) return 0;
    *n = nlo; return 1;
}

/* ---------- winding pudelka przez 4 boki probkowane (kroki 4,5) ---------- */
static int
box_wind(long *W, double sl, double sr, double tb, double tt, double *width)
{
    acb_t f1, f2, f3, f4; arb_t dtot, twopi; int ok;
    acb_init(f1); acb_init(f2); acb_init(f3); acb_init(f4); arb_init(dtot); arb_init(twopi);
    Zpt(f1, sl, tb); Zpt(f2, sr, tb); Zpt(f3, sr, tt); Zpt(f4, sl, tt);
    ok = seg_arg(dtot, 1, tb, sl, f1, sr, f2, 0);
    if (ok) ok = seg_arg(dtot, 0, sr, tb, f2, tt, f3, 0);
    if (ok) ok = seg_arg(dtot, 1, tt, sr, f3, sl, f4, 0);
    if (ok) ok = seg_arg(dtot, 0, sl, tt, f4, tb, f1, 0);
    arb_const_pi(twopi, prec); arb_mul_2exp_si(twopi, twopi, 1);
    arb_div(dtot, dtot, twopi, prec);
    *width = 2.0 * mag_get_d(arb_radref(dtot));
    if (ok) ok = arb_unique_int(W, dtot);
    acb_clear(f1); acb_clear(f2); acb_clear(f3); acb_clear(f4); arb_clear(dtot); arb_clear(twopi);
    return ok;
}

/* ---------- boki pionowe wzorem (kroki 2,3) ---------- */
static void
imlgX(arb_t res, double t)
{
    acb_t s, oms, l1, l2, c; arb_t lg;
    acb_init(s); acb_init(oms); acb_init(l1); acb_init(l2); acb_init(c); arb_init(lg);
    acb_set_d_d(s, sigL, t);
    acb_sub_ui(oms, s, 1, prec); acb_neg(oms, oms);           /* 1 - s */
    acb_lgamma(l1, oms, prec); acb_lgamma(l2, s, prec);
    sqrtD_arb(lg, prec);
    arb_const_pi(acb_realref(c), prec); arb_mul_2exp_si(acb_realref(c), acb_realref(c), 1);
    arb_div(lg, lg, acb_realref(c), prec); arb_log(lg, lg, prec); /* log(sqrt|D|/2pi) */
    acb_mul_2exp_si(c, s, 1); acb_sub_ui(c, c, 1, prec); acb_neg(c, c); /* 1 - 2s */
    acb_mul_arb(c, c, lg, prec);
    acb_add(c, c, l1, prec); acb_sub(c, c, l2, prec);
    arb_set(res, acb_imagref(c));
    acb_clear(s); acb_clear(oms); acb_clear(l1); acb_clear(l2); acb_clear(c); arb_clear(lg);
}

static int
vertical_sides(arb_t dtot, double ta, double tb)
{
    acb_t fa, fb; arb_t aa, ab, xa, xb; int ok = 1;
    if (sur)
    {   /* M2: prawy bok z enklozur (kawalki poczatkowe sur_vchunk = 1/16, dalej dzieli seg_arg; do 20.10.2026: 0.5, co dawalo
         * ok. 45% nieudanych enklozur na poziomach 0-2), lewy bok = prawy (Z_sur(1 - conj s) = conj Z_sur(s)) */
        arb_t dr; acb_t f0, f1; double t, tn;
        arb_init(dr); acb_init(f0); acb_init(f1);
        sur_side_begin("prawy bok pionowy sigma=%g", sigR);
        Zpt(f0, sigR, ta);
        for (t = ta; t < tb - 1e-12 && ok; t = tn)
        {
            tn = (t + sur_vchunk >= tb - 1e-12) ? tb : t + sur_vchunk;
            Zpt(f1, sigR, tn);
            ok = seg_arg(dr, 0, sigR, t, f0, tn, f1, 0);
            acb_set(f0, f1);
        }
        sur_side_end(ok);
        arb_add(dtot, dtot, dr, prec); arb_add(dtot, dtot, dr, prec);
        arb_clear(dr); acb_clear(f0); acb_clear(f1);
        return ok;
    }
    acb_init(fa); acb_init(fb); arb_init(aa); arb_init(ab); arb_init(xa); arb_init(xb);
    Zpt(fa, sigR, ta); Zpt(fb, sigR, tb);
    if (!arb_is_positive(acb_realref(fa)) || !arb_is_positive(acb_realref(fb))) ok = 0;
    acb_arg(aa, fa, prec); acb_arg(ab, fb, prec);
    imlgX(xa, ta); imlgX(xb, tb);
    arb_sub(ab, ab, aa, prec);          /* prawy: arg(T) - arg(ta) */
    arb_add(dtot, dtot, ab, prec);
    arb_add(dtot, dtot, ab, prec);      /* lewy: ten sam skladnik + roznica ImlgX */
    arb_sub(xa, xa, xb, prec);
    arb_add(dtot, dtot, xa, prec);
    acb_clear(fa); acb_clear(fb); arb_clear(aa); arb_clear(ab); arb_clear(xa); arb_clear(xb);
    return ok;
}

/* winding prostokata [sigL,sigR] x [ta,tb] z bokami pionowymi ze wzoru */
static int
rect_wind(long *W, double ta, double tb, double *width)
{
    acb_t f1, f2, f3, f4; arb_t dtot, twopi; int ok;
    acb_init(f1); acb_init(f2); acb_init(f3); acb_init(f4); arb_init(dtot); arb_init(twopi);
    Zpt(f1, sigL, ta); Zpt(f2, sigR, ta); Zpt(f3, sigR, tb); Zpt(f4, sigL, tb);
    if (sur) sur_side_begin("bok dolny poziomy t=%g", ta);
    ok = seg_arg(dtot, 1, ta, sigL, f1, sigR, f2, 0);           /* dol: lewo -> prawo */
    if (sur) sur_side_end(ok);
    if (sur && ok) sur_side_begin("bok gorny poziomy t=%g", tb);
    if (ok) ok = seg_arg(dtot, 1, tb, sigR, f3, sigL, f4, 0);   /* gora: prawo -> lewo */
    if (sur) sur_side_end(ok);
    if (ok) ok = vertical_sides(dtot, ta, tb);
    arb_const_pi(twopi, prec); arb_mul_2exp_si(twopi, twopi, 1);
    arb_div(dtot, dtot, twopi, prec);
    *width = 2.0 * mag_get_d(arb_radref(dtot));
    if (ok) ok = arb_unique_int(W, dtot);
    acb_clear(f1); acb_clear(f2); acb_clear(f3); acb_clear(f4); arb_clear(dtot); arb_clear(twopi);
    return ok;
}

/* ---------- znak Lambda_Q(1/2+it) (krok 6) ---------- */
static long n_im_bad = 0;
/* |Z| jako double do wykrywania minimow (kandydaci na zera poza prosta: scan_line, scan_vertical). Zwykly tryb: jak dotad (bit w bit).
 * Tryb sur (20.10.2026): Z_sur jest w normalizacji ukonczonej (Gamma(s + i tau_k) e^{pi tau_k/2}), |Z_sur(sigma + it)| ~ e^{-pi t/2} t^(sigma-1/2);
 * dla t > ok. 474 to jest < 2^-1074, arf_get_d daje 0, warunek minimum az[j] < az[j +- 1] nigdy nie zachodzi i kandydaci znikaja (zmierzone:
 * najwyzsze znalezione pary w stanach -20/-40/-84 sur1: t = 472.2, 471.9; N_tot = 1824 wobec 1236 + 272 zer znalezionych). W trybie sur
 * zwracamy wiec |Z| e^{pi t/2} (przez logarytm; trend usuniety: to samo uporzadkowanie minimow, brak niedomiaru, dolki nie sa maskowane
 * trendem 14.5% na krok 0.1). */
static double
absz_d(const arb_t ab, double t)
{
    arb_t lg; double v;
    if (!sur) return arf_get_d(arb_midref(ab), ARF_RND_NEAR);
    if (arf_is_zero(arb_midref(ab))) return 0.0;
    arb_init(lg);
    arb_log_arf(lg, arb_midref(ab), 64);
    v = arf_get_d(arb_midref(lg), ARF_RND_NEAR) + 1.5707963267948966 * t;
    arb_clear(lg);
    return exp(v);
}
static int
hardy_sign(double t, double *absZ)
{
    acb_t s, z, fac, g; arb_t c, ab; int sg = 0;
    acb_init(s); acb_init(z); acb_init(fac); acb_init(g); arb_init(c); arb_init(ab);
    acb_set_d_d(s, 0.5, t);
    Zacb(z, s);
    if (absZ) { acb_abs(ab, z, prec); *absZ = absz_d(ab, t); }
    if (!sur)
    {   /* Z_sur jest juz ukonczona (rzeczywista na prostej); dla Z_Q mnozymy przez czynnik Gamma */
    acb_gamma(g, s, prec);
    sqrtD_arb(c, prec);
    arb_const_pi(acb_realref(fac), prec); arb_mul_2exp_si(acb_realref(fac), acb_realref(fac), 1);
    arb_div(c, c, acb_realref(fac), prec);
    acb_set_arb(fac, c); acb_pow(fac, fac, s, prec);
    acb_mul(fac, fac, g, prec); acb_mul(z, z, fac, prec);      /* Lambda_Q */
    }
    if (arb_is_positive(acb_realref(z))) sg = 1;
    else if (arb_is_negative(acb_realref(z))) sg = -1;
    if (!arb_contains_zero(acb_imagref(z))) n_im_bad++;
    acb_clear(s); acb_clear(z); acb_clear(fac); acb_clear(g); arb_clear(c); arb_clear(ab);
    return sg;
}

/* ---------- listy zer ---------- */
typedef struct { double re, im, eps; int cert, mcert; double meps; } offzero_t;
static offzero_t *offz = NULL; static int noff = 0, capoff = 0;
typedef struct { double tlo, thi; } onzero_t;
static onzero_t *onz = NULL; static int non = 0, capon = 0;

static int
add_off(double re, double im)
{
    int i;
    for (i = 0; i < noff; i++)
        if (fabs(offz[i].re - re) < 1e-7 && fabs(offz[i].im - im) < 1e-7) return 0;
    if (noff == capoff) { capoff = capoff ? 2 * capoff : 256; offz = realloc(offz, capoff * sizeof(offzero_t)); }
    offz[noff].re = re; offz[noff].im = im; offz[noff].eps = 0; offz[noff].cert = 0; offz[noff].mcert = 0; offz[noff].meps = 0;
    noff++;
    return 1;
}
static void
add_on(double tlo, double thi)
{
    if (non == capon) { capon = capon ? 2 * capon : 1024; onz = realloc(onz, capon * sizeof(onzero_t)); }
    onz[non].tlo = tlo; onz[non].thi = thi; non++;
}
static int cmp_on(const void *a, const void *b)
{ double x = ((const onzero_t *) a)->tlo, y = ((const onzero_t *) b)->tlo; return (x < y) ? -1 : (x > y); }
static int cmp_off(const void *a, const void *b)
{ double x = ((const offzero_t *) a)->im, y = ((const offzero_t *) b)->im; return (x < y) ? -1 : (x > y); }

/* bisekcja znaku w przedziale [a,b] (znaki sa != sb, oba != 0) */
static void
refine_on(double *a, double *b, int sa, int steps)
{
    int k;
    for (k = 0; k < steps; k++)
    {
        double m = 0.5 * (*a + *b);
        int sm = hardy_sign(m, NULL);
        if (sm == 0) return;
        if (sm == sa) *a = m; else *b = m;
    }
}

/* scan [ta,tb] krokiem h: dodaje przedzialy zmian znaku; zwraca liczbe prob nieokreslonych */
static long
scan_line(double ta, double tb, double h, int do_candidates)
{
    long J = (long) ceil((tb - ta) / h - 1e-9), j, nbad = 0;
    double *tg = malloc((J + 1) * sizeof(double)), *az = malloc((J + 1) * sizeof(double));
    int *sg = malloc((J + 1) * sizeof(int));
    long prev = -1;
    for (j = 0; j <= J; j++)
    {
        tg[j] = (j == J) ? tb : ta + j * h;
        sg[j] = hardy_sign(tg[j], &az[j]);
        if (sg[j] == 0) nbad++;
    }
    for (j = 0; j <= J; j++)
    {
        if (sg[j] == 0) continue;
        if (prev >= 0 && sg[j] * sg[prev] < 0)
        {
            double a = tg[prev], b = tg[j];
            refine_on(&a, &b, sg[prev], 25);
            add_on(a, b);
        }
        prev = j;
    }
    if (do_candidates)
    {
        /* minima |Z_Q(1/2+it)| bez zmiany znaku w sasiedztwie: kandydaci na pary poza prosta */
        extern int newton_off(double *re, double *im, double s0r, double s0i);
        for (j = 1; j < J; j++)
        {
            if (az[j] < az[j - 1] && az[j] < az[j + 1] && sg[j] != 0 && sg[j - 1] == sg[j] && sg[j + 1] == sg[j])
            {
                double re, im;
                if (newton_off(&re, &im, 0.52, tg[j]) && re > 0.5 + 1e-8) add_off(re, im);
                if (newton_off(&re, &im, 0.75, tg[j]) && re > 0.5 + 1e-8) add_off(re, im);
            }
        }
    }
    free(tg); free(az); free(sg);
    return nbad;
}

int newton_off(double *re, double *im, double s0r, double s0i);

/* kandydaci z minimow |Z_Q(sigma+it)| na linii pionowej sigma (krok step):
 * z kazdego minimum lokalnego Newton; zero poza prosta w odleglosci < ~1 od
 * linii daje na niej minimum |Z_Q| (zera sa izolowane w skali odstepu ~1). */
static long
scan_vertical(double sigma, double ta, double tb, double step)
{
    long J = (long) ceil((tb - ta) / step - 1e-9), j, added = 0;
    double *az = malloc((J + 1) * sizeof(double));
    acb_t f; arb_t ab; acb_init(f); arb_init(ab);
    for (j = 0; j <= J; j++)
    {
        double t = (j == J) ? tb : ta + j * step;
        Zpt(f, sigma, t); acb_abs(ab, f, prec);
        az[j] = absz_d(ab, t);
    }
    for (j = 1; j < J; j++)
        if (az[j] < az[j - 1] && az[j] < az[j + 1])
        {
            double re, im, t = ta + j * step;
            if (newton_off(&re, &im, sigma, t) && re > 0.5 + 1e-8 && im >= DELTA && im <= Tmax) added += add_off(re, im);
        }
    free(az); acb_clear(f); arb_clear(ab);
    return added;
}

/* usuwa przedzialy zer na prostej o srodku w [ta,tb] */
static void
remove_on_in(double ta, double tb)
{
    int i, k = 0;
    for (i = 0; i < non; i++)
    {
        double m = 0.5 * (onz[i].tlo + onz[i].thi);
        if (m < ta || m > tb) onz[k++] = onz[i];
    }
    non = k;
}

/* ---------- Newton (krok 7) ---------- */
int
newton_off(double *re, double *im, double s0r, double s0i)
{
    acb_ptr j = _acb_vec_init(2); acb_t s, step; arb_t ab; int it, ok = 0;
    acb_init(s); acb_init(step); arb_init(ab);
    acb_set_d_d(s, s0r, s0i);
    for (it = 0; it < 30; it++)
    {
        double sr, si, st;
        if (irr)
        {   /* pochodna z ilorazu roznicowego (Newton jest tylko lokalizatorem; certyfikat daja pudelka) */
            acb_t sp, sm, fp, fm; acb_init(sp); acb_init(sm); acb_init(fp); acb_init(fm);
            arb_t hh; arb_init(hh); arb_one(hh); arb_mul_2exp_si(hh, hh, -24);
            zq_irr_eval(j, s);
            acb_set(sp, s); arb_add(acb_realref(sp), acb_realref(sp), hh, prec);
            acb_set(sm, s); arb_sub(acb_realref(sm), acb_realref(sm), hh, prec);
            zq_irr_eval(fp, sp); zq_irr_eval(fm, sm);
            acb_sub(j + 1, fp, fm, prec); acb_mul_2exp_si(j + 1, j + 1, 23);      /* (f(s+h) - f(s-h)) / (2h), h = 2^-24 */
            acb_clear(sp); acb_clear(sm); acb_clear(fp); acb_clear(fm); arb_clear(hh);
        }
        else if (sur) zq_sur_jet(j, s, 2); else zq_genus_jet(j, &Z, s, 2, prec);
        nevals++;
        if (acb_contains_zero(j + 1)) break;
        acb_div(step, j, j + 1, prec);
        acb_sub(s, s, step, prec);
        acb_get_mid(s, s);
        sr = arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR);
        si = arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR);
        acb_abs(ab, step, prec); st = arf_get_d(arb_midref(ab), ARF_RND_NEAR);
        if (sr < sigL || sr > sigR || si < 0 || si > Tmax + 2) break;
        if (st < 1e-13) { ok = 1; *re = sr; *im = si; break; }
    }
    _acb_vec_clear(j, 2); acb_clear(s); acb_clear(step); arb_clear(ab);
    return ok;
}

/* certyfikat pudelka wokol (re,im): dokladnie jedno zero; zwraca eps */
static int
certify_box(double re, double im, double *eps_out)
{
    double eps, width; long W;
    for (eps = 1e-5; eps >= 1e-10; eps /= 10)
    {
        if (re - eps <= 0.5 && re + eps >= 0.5) continue;
        if (re - eps < sigL || re + eps > sigR || im - eps < DELTA || im + eps > Tmax) continue;
        if (box_wind(&W, re - eps, re + eps, im - eps, im + eps, &width) && W == 1) { *eps_out = eps; return 1; }
    }
    return 0;
}

static void
certify_all(void)
{
    int i;
    for (i = 0; i < noff; i++)
    {
        if (!offz[i].cert) offz[i].cert = certify_box(offz[i].re, offz[i].im, &offz[i].eps);
        if (!offz[i].mcert) offz[i].mcert = certify_box(1.0 - offz[i].re, offz[i].im, &offz[i].meps);
    }
}

static long count_on_in(double ta, double tb)
{ long i, c = 0; for (i = 0; i < non; i++) { double m = 0.5 * (onz[i].tlo + onz[i].thi); if (m >= ta && m <= tb) c++; } return c; }
static long count_off_in(double ta, double tb)
{ long i, c = 0; for (i = 0; i < noff; i++) if (offz[i].im >= ta && offz[i].im <= tb) c += offz[i].cert + offz[i].mcert; return c; }

/* ---------- punkt kontrolny i tryby rownolegle (18.10.2026) ----------
 * Plik stanu: "ZQSTAN01", int etap, int non, int noff, int 0, non x onzero_t, noff x offzero_t
 * (ten sam uklad, co zrzut z pamieci dzialajacego procesu: kod/zq_zrzut_stanu.py).
 * Etap 1 = po kroku 6 (zera na prostej), 2 = po kroku 7b (kandydaci kompletni; flagi cert
 * w rekordach mowia, ktore pudelka sa juz certyfikowane). Tryby w main:
 *   skan K k  - kroki 6 i 7b tylko na pasmie k z K przedzialu [DELTA,T] (siatka prob wspolna
 *               z przebiegiem pelnym, pasma z zakladka h, zero przypisane pasmu po srodku
 *               przedzialu), zapis out/zq_stan_..._skan<k>.bin;
 *   cert K k  - z glownego pliku stanu (etap 2) certyfikuje pary o indeksie i = k (mod K),
 *               zapis postepu do out/zq_stan_..._cz<k>.bin (wznawialny);
 *   scal K    - scala stan glowny (jesli jest) z czesciami skan<k> i cz<k>, zapisuje stan
 *               glowny i konczy przebieg (reszta certyfikacji, winding, krok 8, CSV);
 *   wznow     - kontynuuje z glownego pliku stanu.
 * Scalanie list: zero na prostej = ten sam przedzial (|tlo - tlo'| < 1e-9); kandydat = ten sam
 * punkt (1e-7, jak add_off); certyfikat przejmowany, jesli ktorakolwiek czesc go ma. */
static int
save_state(const char *path, int stage)
{
    FILE *f = fopen(path, "wb"); int hdr[4];
    if (!f) return 0;
    hdr[0] = stage; hdr[1] = non; hdr[2] = noff; hdr[3] = 0;
    fwrite("ZQSTAN01", 1, 8, f); fwrite(hdr, sizeof(int), 4, f);
    if (non) fwrite(onz, sizeof(onzero_t), non, f);
    if (noff) fwrite(offz, sizeof(offzero_t), noff, f);
    fclose(f); return 1;
}

/* wczytuje stan: merge=0 zastepuje listy, merge=1 dopisuje bez duplikatow; zwraca etap albo -1 */
static int
load_state(const char *path, int merge)
{
    FILE *f = fopen(path, "rb"); char magic[8]; int hdr[4], i, k;
    if (!f) return -1;
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, "ZQSTAN01", 8) != 0 || fread(hdr, sizeof(int), 4, f) != 4) { fclose(f); return -1; }
    if (!merge) { non = 0; noff = 0; }
    for (i = 0; i < hdr[1]; i++)
    {
        onzero_t z; if (fread(&z, sizeof z, 1, f) != 1) break;
        if (merge) { for (k = 0; k < non; k++) if (fabs(onz[k].tlo - z.tlo) < 1e-9) break; if (k < non) continue; }
        add_on(z.tlo, z.thi);
    }
    for (i = 0; i < hdr[2]; i++)
    {
        offzero_t z; if (fread(&z, sizeof z, 1, f) != 1) break;
        for (k = 0; k < noff; k++) if (fabs(offz[k].re - z.re) < 1e-7 && fabs(offz[k].im - z.im) < 1e-7) break;
        if (k == noff) add_off(z.re, z.im);
        if (z.cert && !offz[k].cert) { offz[k].cert = z.cert; offz[k].eps = z.eps; }
        if (z.mcert && !offz[k].mcert) { offz[k].mcert = z.mcert; offz[k].meps = z.meps; }
    }
    fclose(f); return hdr[0];
}

/* certyfikuje pary o indeksie i = k (mod K) (K = 1: wszystkie), zapisujac stan co save_every s */
static void
certify_all_part(int K, int k)
{
    int i;
    for (i = 0; i < noff; i++)
    {
        if (K > 1 && (i % K) != k) continue;
        if (!offz[i].cert) offz[i].cert = certify_box(offz[i].re, offz[i].im, &offz[i].eps);
        if (!offz[i].mcert) offz[i].mcert = certify_box(1.0 - offz[i].re, offz[i].im, &offz[i].meps);
        if (stan_fn[0] && time(NULL) - last_save >= save_every) { save_state(stan_fn, 2); last_save = time(NULL); }
    }
    if (stan_fn[0]) { save_state(stan_fn, 2); last_save = time(NULL); }
}

/* zostawia tylko zera na prostej o srodku w [ta, tb) (last: [ta, tb]) */
static void
keep_on_in(double ta, double tb, int last)
{
    int i, k = 0;
    for (i = 0; i < non; i++)
    {
        double m = 0.5 * (onz[i].tlo + onz[i].thi);
        if (m >= ta && (m < tb || (last && m <= tb))) onz[k++] = onz[i];
    }
    non = k;
}

/* ---------- lokalizacja niezgodnosci (krok 8) ---------- */
static int
resolve(double ta, double tb, int depth)
{
    long W, on, off; double width;
    if (!rect_wind(&W, ta, tb, &width)) { LOG("  blok [%.4f,%.4f]: winding NIEJEDNOZNACZNY (szer. %.3f)\n", ta, tb, width); return 0; }
    on = count_on_in(ta, tb); off = count_off_in(ta, tb);
    if (W == on + off) return 1;
    LOG("  blok [%.4f,%.4f]: W=%ld, na prostej %ld, poza (cert.) %ld -> brak %ld\n", ta, tb, W, on, off, W - on - off);
    if (tb - ta > 1.0)
    {
        double tm = 0.5 * (ta + tb);
        int r1 = resolve(ta, tm, depth + 1), r2 = resolve(tm, tb, depth + 1);
        return r1 && r2;
    }
    {   /* blok <= 1: Newton z siatki, potem gesty scan */
        double sg0[12] = {0.51, 0.55, 0.6, 0.7, 0.85, 1.0, 1.2, 1.5, 1.8, 2.2, 2.6, 2.9};
        double t0; int k, added = 0, nsg0 = sur ? 12 : 9;
        for (t0 = ta; t0 <= tb + 1e-12; t0 += 0.05)
            for (k = 0; k < nsg0; k++)
            {
                double re, im;
                if (sg0[k] >= sigR) continue;
                if (newton_off(&re, &im, sg0[k], t0) && re > 0.5 + 1e-8 && im >= DELTA && im <= Tmax) added += add_off(re, im);
            }
        certify_all();
        remove_on_in(ta, tb);
        scan_line(ta, tb, hstep / 20.0, 0);
        qsort(onz, non, sizeof(onzero_t), cmp_on);
        on = count_on_in(ta, tb); off = count_off_in(ta, tb);
        LOG("  blok [%.4f,%.4f] po Newtonie z siatki (+%d) i scanie h/20: W=%ld, na prostej %ld, poza %ld -> %s\n",
            ta, tb, added, W, on, off, (W == on + off) ? "ZGODNE" : (tb - ta > 0.004) ? "dalszy podzial" : "gesty scan");
        if (W == on + off) return 1;
        /* para zer na prostej blizszych niz h/20 (np. zero zeta i zero L(chi_D) dla h = 1,
         * 15.10.2026: D=-4 przy t=437.582, odleglosc 5e-4): zawezic blok windingiem
         * (tanie: jeden bok poziomy na podzial), potem scan z krokiem (szerokosc)/5000. */
        if (tb - ta > 0.004)
        {
            double tm = 0.5 * (ta + tb);
            int r1 = resolve(ta, tm, depth + 1), r2 = resolve(tm, tb, depth + 1);
            return r1 && r2;
        }
        {
            double fine = (tb - ta) / 5000.0;
            remove_on_in(ta, tb);
            scan_line(ta, tb, fine, 0);
            qsort(onz, non, sizeof(onzero_t), cmp_on);
            on = count_on_in(ta, tb); off = count_off_in(ta, tb);
            if (W != on + off)
            {   /* 08.12.2026 (B par.9 (s), M2 -148 ziarno 4): para zer tuz przy prostej (Re - 1/2 < 0.01) nie zmienia znaku
                 * na prostej i lezy pod siatka sg0 (od 0.51, w t co 0.05) - Newton z gestej siatki przy prostej;
                 * certyfikat nadal tylko z pudelek (krok 7), wiec galaz moze jedynie domknac, nie oslabic. */
                double sgn[10] = {0.5001, 0.5005, 0.501, 0.502, 0.505, 0.51, 0.52, 0.53, 0.54, 0.55};
                int kk2, jt, added2 = 0;
                for (jt = 0; jt <= 8; jt++)
                    for (kk2 = 0; kk2 < 10; kk2++)
                    {
                        double re, im;
                        if (newton_off(&re, &im, sgn[kk2], ta + jt * (tb - ta) / 8.0) && re > 0.5 + 1e-8 && im >= DELTA && im <= Tmax) added2 += add_off(re, im);
                    }
                certify_all();
                on = count_on_in(ta, tb); off = count_off_in(ta, tb);
                LOG("  blok [%.6f,%.6f] po Newtonie z gestej siatki przy prostej (+%d): W=%ld, na prostej %ld, poza %ld\n",
                    ta, tb, added2, W, on, off);
            }
            LOG("  blok [%.6f,%.6f] po scanie krok %.2e: W=%ld, na prostej %ld, poza %ld -> %s\n",
                ta, tb, fine, W, on, off, (W == on + off) ? "ZGODNE" : "NIEROZSTRZYGNIETY");
            return (W == on + off);
        }
    }
}

int
main(int argc, char **argv)
{
    long D; double T; char cand[512] = ""; char fn[512];
    acb_t s, f; arb_t ub; long W, Wsmall, i; double width;
    long nbad; int ok_sig = 0, certified = 0, resolved = 1, k;
    char mode[16] = "pelny"; int K = 1, kk = 0, stage = 0;
    time_t t0 = time(NULL);
    double sigs[5] = {1.5, 1.75, 2.0, 2.5, 3.0};
    if (argc < 3) { fprintf(stderr, "uzycie: zq_cert D T [prec] [h] [kandydaci|-] [pelny|pasek|wznow|skan K k|cert K k|scal K]\n"); return 1; }
    if (argv[1][0] == 'r') { irr = 1; lam2_irr = atof(argv[1] + 1); D = 0; zq_form_diag(&form_rot, lam2_irr); if (getenv("ZQ_ROT_DELTA")) rot_delta = atof(getenv("ZQ_ROT_DELTA")); }
    else if (argv[1][0] == 'q')
    {   /* forma (a,b,c): q<a>_<b>_<c>; tylko formy glowne zredukowane a = 1, |b| <= 1, c >= 2 (a_1 = 2, Q_min = 1) */
        long qa, qb, qc;
        if (sscanf(argv[1] + 1, "%ld_%ld_%ld", &qa, &qb, &qc) != 3 || !zq_form_abc(&form_rot, qa, qb, qc) || qa != 1 || labs(qb) > 1 || qc < 2)
        { fprintf(stderr, "zla forma %s (wymagane q1_b_c, |b| <= 1, c >= 2, D = b^2 - 4c < 0)\n", argv[1]); return 1; }
        irr = 1; D = -form_rot.absD; if (getenv("ZQ_ROT_DELTA")) rot_delta = atof(getenv("ZQ_ROT_DELTA"));
    }
    else D = atol(argv[1]);
    strncpy(Dstr, argv[1], 63);
    if (irr && getenv("ZQ_SUR")) { fprintf(stderr, "ZQ_SUR (M2) nie dziala z formami r<lam2>/q<a>_<b>_<c> (hardy_sign bez czynnika Gamma; recenzja 20.10 III)\n"); return 1; }
    if (irr && getenv("ZQ_SUR2")) { fprintf(stderr, "ZQ_SUR2 (M2') nie dziala z formami r<lam2>/q<a>_<b>_<c> (jak ZQ_SUR)\n"); return 1; }
    if (getenv("ZQ_SUR") && getenv("ZQ_SUR2")) { fprintf(stderr, "ZQ_SUR i ZQ_SUR2 jednoczesnie: blad (jeden surogat na przebieg)\n"); return 1; }
    T = atof(argv[2]); Tmax = T;
    if (argc > 3) prec = atol(argv[3]);
    if (argc > 4) hstep = atof(argv[4]);
    if (argc > 5 && strcmp(argv[5], "-") != 0) strncpy(cand, argv[5], 511);
    if (argc > 6) strncpy(mode, argv[6], 15);
    if (argc > 7) K = atoi(argv[7]);
    if (argc > 8) kk = atoi(argv[8]);
    if (getenv("ZQ_ZAPIS_S")) save_every = atoi(getenv("ZQ_ZAPIS_S"));
    if (K < 1 || kk < 0 || kk >= K) { fprintf(stderr, "zle K, k\n"); return 1; }
    if (irr) { if (!form_rot.abc && !(lam2_irr > 0)) { fprintf(stderr, "zle lam2\n"); return 1; } a1 = 2; }
    else
    {
        if (!zq_genus_init(&Z, D)) { fprintf(stderr, "D=%ld: nie fundamentalny albo blad inicjalizacji\n", D); return 1; }
        a1 = (D == -4) ? 4 : 2;
    }
    if (getenv("ZQ_SUR"))
    {   /* M2: model surogatowy (opis przy zq_sur_jet) */
        sur = 1; sur_seed = atol(getenv("ZQ_SUR")); sprintf(sfx, "_sur%ld", sur_seed); nsgs = 9;
        sm_x = (unsigned long long) sur_seed * 0x9E3779B97F4A7C15ULL + 20261019ULL;
        for (k = 0; k < Z.npairs; k++) tau[k] = 20.0 + 30.0 * sm_next();
    }
    else if (getenv("ZQ_SUR2"))
    {   /* M2' (K6b, 28.10.2026): surogat zachowujacy szkielet (opis przy sur2_S_right); jedno tau na losowanie. Generator: jedno wywolanie sm_next na ziarno
         * z mieszanego stanu (mnoznik niezwiazany ze splitmix64), wiec bez lancucha tau_2(s) = tau_1(s+1) trybu sur (ULTRAPLAN 11.5) */
        sur = 1; sur2 = 1; sur_seed = atol(getenv("ZQ_SUR2")); sprintf(sfx, "_sur2_%ld", sur_seed); nsgs = 9;
        sm_x = (unsigned long long) sur_seed * 0xD1B54A32D192ED03ULL + 20261028ULL;
        sur2_tau = 20.0 + 30.0 * sm_next();
        if (getenv("ZQ_SUR2_TAU")) { sur2_tau = atof(getenv("ZQ_SUR2_TAU")); sur2_test = 1; }
        if (getenv("ZQ_SUR2_CENTR")) sur2_centered = atoi(getenv("ZQ_SUR2_CENTR"));      /* 0: kule bez formy sredniowartosciowej (porownania) */
        if (getenv("ZQ_SUR2_REFL")) sur2_refl = atoi(getenv("ZQ_SUR2_REFL"));            /* 0: bez odbicia Re < 1/2 -> Re > 1/2 (porownania) */
        for (k = 0; k < Z.npairs; k++) tau[k] = sur2_tau;
    }
    guard_on = sur || (!irr && Tmax > 1000.0);                   /* straznik szerokich kul (opis przy wide_ball) */
    if (getenv("ZQ_GUARD")) guard_on = atoi(getenv("ZQ_GUARD"));
    if (getenv("ZQ_GUARD_IM")) guard_im = atof(getenv("ZQ_GUARD_IM"));
    if (getenv("ZQ_GUARD_R")) guard_r = atof(getenv("ZQ_GUARD_R"));
    if (getenv("ZQ_SUR_VCHUNK")) sur_vchunk = atof(getenv("ZQ_SUR_VCHUNK"));
    if (getenv("ZQ_SUR_PROG_S")) sur_prog_s = atoi(getenv("ZQ_SUR_PROG_S"));
    run_t0 = t0;
    sprintf(stan_main, "out/zq_stan_D%s_T%g%s.bin", Dstr, T, sfx); strcpy(stan_fn, stan_main);
    if (!strcmp(mode, "cert")) { sprintf(fn, "out/zq_cert_D%s_T%g%s_cz%d.txt", Dstr, T, sfx, kk); sprintf(stan_fn, "out/zq_stan_D%s_T%g%s_cz%d.bin", Dstr, T, sfx, kk); }
    else if (!strcmp(mode, "skan")) { sprintf(fn, "out/zq_cert_D%s_T%g%s_skan%d.txt", Dstr, T, sfx, kk); sprintf(stan_fn, "out/zq_stan_D%s_T%g%s_skan%d.bin", Dstr, T, sfx, kk); }
    else sprintf(fn, "out/zq_cert_D%s_T%g%s.txt", Dstr, T, sfx);
    /* pasek, wznow, scal dopisuja do dziennika, nie nadpisuja */
    flog = fopen(fn, (!strcmp(mode, "pasek") || !strcmp(mode, "wznow") || !strcmp(mode, "scal")) ? "a" : "w");
    LOG("# zq_cert.c (Arb/FLINT %s), D=%ld, T=%g, prec=%ld, h=%g, DELTA=%g, kandydaci: %s, tryb: %s K=%d k=%d, zapis stanu co %d s\n",
        FLINT_VERSION, D, T, (long) prec, hstep, DELTA, cand[0] ? cand : "(brak)", mode, K, kk, save_every);
    if (irr && form_rot.abc) LOG("# forma (a,b,c): Q = %ld m^2 + %ld m n + %ld n^2, D = %ld (Z_Q wprost z sumy po siatce, bez zalozenia o grupie klas); ewaluator kod/zq_rot.h (obrocony kontur, elipsa, forma dualna (4/|D|)(c m^2 - b m n + a n^2)), delta = %g\n", form_rot.a, form_rot.b, form_rot.c, -form_rot.absD, rot_delta);
    else if (irr) LOG("# forma niewymierna: Q = m^2 + lam2 n^2, lam2 = %.17g (double), D = -4 lam2 = %.17g; ewaluator kod/zq_rot.h, delta = %g\n", lam2_irr, -4.0 * lam2_irr, rot_delta);
    else
    {
    zq_genus_print(&Z);
    if (flog) { fprintf(flog, "# "); for (k = 0; k < Z.npairs; k++) fprintf(flog, "{%ld,%ld} ", Z.d1[k], Z.d2[k]); fprintf(flog, " w=%d h=%d\n", Z.w, Z.npairs); }
    }
    if (sur2)
    {
        LOG("# M2' tryb sur2 (B par.5 (f)): Z_sur'(s) = T(s) + T(1-s) + exp(pi tau/2) B(s + i tau), B = Lambda_Q - T(s) - T(1-s), T(s) = 2 (sqrt|D|/2pi)^s Gamma(s) zeta(2s); ziarno %ld, tau = %.6f\n", sur_seed, sur2_tau);
        LOG("# sur2: tau (double) = %.17g%s; kule: %s; %s\n", sur2_tau, sur2_test ? "; TEST: ZQ_SUR2_TAU nadpisuje losowane tau (walidacja, nie losowanie M2')" : "",
            sur2_centered ? "Z(U) wprost, a gdy zawiera 0 - przeciete z forma sredniowartosciowa Z(m) + (s-m) Z'(U)" : "Z(U) wprost (ZQ_SUR2_CENTR=0)",
            sur2_refl ? "srodek o Re < 1/2: odbicie Z(s) = conj Z((1 - Re s) + i Im s)" : "bez odbicia (ZQ_SUR2_REFL=0)");
    }
    else if (sur)
    {
        LOG("# M2 tryb sur (B par.5): Z_sur(s) = (w/h) sum_k exp(pi tau_k/2) Lambda_k(s + i tau_k); ziarno %ld, tau =", sur_seed);
        for (k = 0; k < Z.npairs; k++) LOG(" %.6f", tau[k]);
        LOG("\n");
    }

    /* krok 1: sigR */
    acb_init(s); acb_init(f); arb_init(ub);
    if (sur)
    {
        sigR = getenv("ZQ_SIGR") ? atof(getenv("ZQ_SIGR")) : 3.0; sigL = 1.0 - sigR; ok_sig = 1;
        LOG("# krok 1 (tryb sur): BEZ dowodu braku zer poza prostokatem; KONWENCJA: zliczane sa zera w [%g,%g] x [%g,%g]\n", sigL, sigR, DELTA, T);
    }
    else
    for (k = 0; k < 5; k++)
    {
        double zs;
        acb_set_d(s, sigs[k]); Zacb(f, s);
        zs = arf_get_d(arb_midref(acb_realref(f)), ARF_RND_NEAR) + mag_get_d(arb_radref(acb_realref(f)));
        if (zs < 2.0 * a1) { sigR = sigs[k]; sigL = 1.0 - sigR; LOG("# krok 1: Z_Q(%g) <= %.6f < 2 a_1 = %d => brak zer dla Re s >= %g i Re s <= %g\n", sigR, zs, 2 * a1, sigR, sigL); ok_sig = 1; break; }
    }
    if (!ok_sig) { LOG("# krok 1 NIEUDANY: Z_Q(3) >= 2 a_1\n"); return 1; }

    if (!strcmp(mode, "pasek"))
    {   /* tryb: tylko pasek przy osi (uzyty 15.10.2026 dla D=-8 po poprawce wyzej) */
        double sl2 = sigL; long ntriv = 0, n;
        if (fabs(sigL - round(sigL)) < 1e-9) sl2 = sigL - 0.1;
        for (n = (long) ceil(sl2); n < 0; n++) ntriv++;
        if (box_wind(&Wsmall, sl2, sigR, -DELTA, DELTA, &width))
        {
            if (sur2) LOG("# pasek [%g,%g] x [-%g,%g]: winding %ld => N_0 = %ld zer nietrywialnych (sur2: bieguny s=0 i s=1: +2, zera trywialne w pudelku: -0)\n",
                          sl2, sigR, DELTA, DELTA, Wsmall, Wsmall + 2);
            else
            LOG("# pasek [%g,%g] x [-%g,%g]: winding %ld => N_0 = %ld zer nietrywialnych (biegun s=1: +1, zera trywialne w pudelku: -%ld)\n",
                sl2, sigR, DELTA, DELTA, Wsmall, Wsmall + 1 - ntriv, ntriv);
        }
        else LOG("# pasek przy osi: winding niejednoznaczny (szer. %.3f)\n", width);
        if (flog) fclose(flog);
        return 0;
    }

    /* ---- tryby rownolegle i wznawianie (18.10.2026; opis przy save_state) ---- */
    if (!strcmp(mode, "skan"))
    {   /* pasmo k z K: kroki 6 i 7b na [ta,tb] z zakladka h (siatka prob wspolna z przebiegiem pelnym) */
        long J = (long) ceil((T - DELTA) / hstep - 1e-9);
        double ta = DELTA + (double) ((J * kk) / K) * hstep, tb = (kk == K - 1) ? T : DELTA + (double) ((J * (kk + 1)) / K) * hstep;
        double sa = (kk == 0) ? DELTA : ta - hstep, sb = (kk == K - 1) ? T : tb + hstep;
        long nv = 0;
        nbad = scan_line(sa, sb, hstep, 1);
        keep_on_in(ta, tb, kk == K - 1);
        qsort(onz, non, sizeof(onzero_t), cmp_on);
        LOG("# krok 6 (pasmo %d/%d = [%g,%g], scan [%g,%g] krok %g): %ld zmian znaku, %ld prob nieokreslonych, Im Lambda poza kula z zerem: %ld razy; czas %lds\n",
            kk, K, ta, tb, sa, sb, hstep, (long) non, nbad, n_im_bad, (long) (time(NULL) - t0));
        for (k = 0; k < nsgs; k++) if (sgs[k] < sigR) nv += scan_vertical(sgs[k], sa, sb, 0.1);
        LOG("# krok 7b (pasmo %d/%d): linie pionowe sigma=0.55..%g, krok 0.1: %ld nowych kandydatow, lacznie %d; czas %lds\n", kk, K, sgs[nsgs - 1], nv, noff, (long) (time(NULL) - t0));
        save_state(stan_fn, 2);
        LOG("# stan czesci zapisany: %s\n", stan_fn);
        if (flog) fclose(flog);
        return 0;
    }
    if (!strcmp(mode, "scal") || !strcmp(mode, "zlacz"))
    {   /* scalenie stanu glownego (jesli jest) z czesciami skan<k> i cz<k>; scal: dalej jak wznow, zlacz: koniec */
        char pf[512]; int st = load_state(stan_main, 1), nparts = 0;
        for (k = 0; k < K; k++)
        {
            sprintf(pf, "out/zq_stan_D%s_T%g%s_skan%d.bin", Dstr, T, sfx, k); if (load_state(pf, 1) >= 0) nparts++;
            sprintf(pf, "out/zq_stan_D%s_T%g%s_cz%d.bin", Dstr, T, sfx, k); if (load_state(pf, 1) >= 0) nparts++;
        }
        if (nparts == 0 && st < 0) { LOG("# scal: brak plikow stanu\n"); return 1; }
        qsort(onz, non, sizeof(onzero_t), cmp_on);
        stage = 2; save_state(stan_fn, 2);
        LOG("# %s: wczytano %d czesci (K=%d)%s: na prostej %d, kandydatow %d, certyfikowanych pudelek %ld; stan glowny zapisany: %s\n",
            mode, nparts, K, st >= 0 ? " + stan glowny" : "", non, noff, count_off_in(DELTA, T), stan_fn);
        if (!strcmp(mode, "zlacz")) { if (flog) fclose(flog); return 0; }
    }
    else if (!strcmp(mode, "wznow") || !strcmp(mode, "cert"))
    {
        stage = load_state(stan_main, 0);
        if (stage < 1) { LOG("# %s: brak albo zly plik stanu %s\n", mode, stan_main); return 1; }
        if (!strcmp(mode, "cert"))
        {
            if (stage < 2) { LOG("# cert: stan glowny bez kroku 7b (etap %d)\n", stage); return 1; }
            load_state(stan_fn, 1);   /* wlasny postep z poprzedniego uruchomienia, jesli jest */
        }
        LOG("# %s: wczytano %s (etap %d): na prostej %d, kandydatow %d, certyfikowanych pudelek %ld\n",
            mode, stan_main, stage, non, noff, count_off_in(DELTA, T));
    }

    if (stage < 1)
    {   /* krok 6: scan */
        nbad = scan_line(DELTA, T, hstep, 1);
        qsort(onz, non, sizeof(onzero_t), cmp_on);
        LOG("# krok 6: scan krok %g: %ld zmian znaku (zera na prostej, dolna granica), %ld prob nieokreslonych, Im Lambda poza kula z zerem: %ld razy; czas %lds\n",
            hstep, (long) non, nbad, n_im_bad, (long) (time(NULL) - t0));
        stage = 1; save_state(stan_fn, 1);
    }
    if (stage < 2)
    {
        /* krok 7: kandydaci z pliku */
        if (cand[0])
        {
            FILE *fc = fopen(cand, "r"); double re, im; long nc = 0, nn = 0;
            if (fc)
            {
                while (fscanf(fc, "%lf %lf", &re, &im) == 2)
                {
                    double r2, i2; nc++;
                    if (newton_off(&r2, &i2, re, im) && r2 > 0.5 + 1e-8) nn += add_off(r2, i2);
                }
                fclose(fc);
            }
            LOG("# krok 7: kandydaci z pliku: %ld wczytanych, %ld nowych po Newtonie\n", nc, nn);
        }
        {   /* krok 7b: minima |Z_Q| na liniach pionowych */
            long nv = 0;
            for (k = 0; k < nsgs; k++) if (sgs[k] < sigR) nv += scan_vertical(sgs[k], DELTA, T, 0.1);
            LOG("# krok 7b: linie pionowe sigma=0.55..%g, krok 0.1: %ld nowych kandydatow; czas %lds\n", sgs[nsgs - 1], nv, (long) (time(NULL) - t0));
        }
        stage = 2; save_state(stan_fn, 2);
    }
    LOG("# krok 7: kandydaci lacznie (Re > 1/2): %d; certyfikacja pudelek%s...\n", noff, !strcmp(mode, "cert") ? " (czesc)" : "");
    last_save = time(NULL);
    if (!strcmp(mode, "cert"))
    {
        long nc = 0, nmine = 0;
        certify_all_part(K, kk);
        for (i = 0; i < noff; i++) if ((i % K) == kk) { nmine += 2; nc += offz[i].cert + offz[i].mcert; }
        LOG("# cert (czesc %d/%d): certyfikowane pudelka %ld z %ld; stan czesci zapisany: %s; czas %lds\n", kk, K, nc, nmine, stan_fn, (long) (time(NULL) - t0));
        if (flog) fclose(flog);
        return 0;
    }
    certify_all_part(1, 0);
    {
        long nc = 0; for (i = 0; i < noff; i++) nc += offz[i].cert + offz[i].mcert;
        LOG("# krok 7: certyfikowane pudelka: %ld (z %d par); czas %lds\n", nc, noff, (long) (time(NULL) - t0));
    }

    /* kroki 2-5: N_tot */
    if (guard_on) LOG("# straznik szerokich kul aktywny (promien Re > %g przy |Im| > %g daje kule nieokreslona; FLINT 3.4 wiesza sie na takich wejsciach), kawalki poczatkowe boku pionowego %g\n", guard_r, guard_im, sur_vchunk);
    if (sur) { sur_verbose = 1; LOG("# kroki 2-5 (tryb sur): boki poziome (t = %g i %g) i prawy bok pionowy z enklozur; postep co %d s\n", DELTA, T, sur_prog_s); }
    if (!rect_wind(&W, DELTA, T, &width)) { LOG("# N_tot: winding NIEJEDNOZNACZNY (szer. %.3f) - przerwane\n", width); return 1; }
    sur_verbose = 0;
    LOG("# kroki 2-5: N_tot = %ld (szerokosc przedzialu windingu %.2e); czas %lds\n", W, width, (long) (time(NULL) - t0));

    /* krok 8 */
    {
        long on = count_on_in(DELTA, T), off = count_off_in(DELTA, T);
        if (W == on + off) certified = 1;
        else
        {
            LOG("# krok 8: niezgodnosc N_tot=%ld vs %ld + %ld - lokalizacja blokow\n", W, on, off);
            resolved = resolve(DELTA, T, 0);
            on = count_on_in(DELTA, T); off = count_off_in(DELTA, T);
            certified = resolved && (W == on + off);
        }
        qsort(offz, noff, sizeof(offzero_t), cmp_off);
        qsort(onz, non, sizeof(onzero_t), cmp_on);
        LOG("# WYNIK D=%ld, T=%g: N_tot=%ld, N_on=%ld, N_off=%ld (certyfikowane pudelka %ld, pary %d), %s\n",
            D, T, W, on, W - on, off, noff, certified ? "CERTYFIKAT ZAMKNIETY" : "BEZ CERTYFIKATU (niezgodnosc)");
        if (W > 0) LOG("# odsetek poza prosta N_off/N_tot = %.4f\n", (double) (W - on) / W);
    }

    /* pasek przy osi rzeczywistej. Jesli sigL jest liczba calkowita (np. -1 dla
     * sigR = 2), lewy bok przechodzilby przez zero trywialne Z_Q(-1) = 0 - wtedy
     * bok przesuniety do sigL - 0.1, a zera trywialne (ujemne calkowite >= lewego
     * boku) odjete; zera nietrywialne maja Re s > sigL (krok 1), wiec sa w pudelku. */
    {
        double sl2 = sigL; long ntriv = 0, n;
        if (fabs(sigL - round(sigL)) < 1e-9) sl2 = sigL - 0.1;
        for (n = (long) ceil(sl2); n < 0; n++) ntriv++;
        if (sur) ntriv = 0;      /* Z_sur: bieguny Gamma i zeta przesuniete o -i tau_k, poza paskiem */
        if (box_wind(&Wsmall, sl2, sigR, -DELTA, DELTA, &width))
        {
            if (sur2)   /* Z_sur' = S + calkowita: bieguny S w s = 0 i s = 1 (B(s + i tau) calkowita), zer trywialnych brak: N_0 = winding + 2 */
                LOG("# pasek [%g,%g] x [-%g,%g]: winding %ld => N_0 = %ld zer nietrywialnych (sur2: bieguny s=0 i s=1: +2, zera trywialne w pudelku: -0)\n",
                    sl2, sigR, DELTA, DELTA, Wsmall, Wsmall + 2);
            else
            LOG("# pasek [%g,%g] x [-%g,%g]: winding %ld => N_0 = %ld zer nietrywialnych (biegun s=1: +%d, zera trywialne w pudelku: -%ld)\n",
                sl2, sigR, DELTA, DELTA, Wsmall, Wsmall + (sur ? 0 : 1) - ntriv, sur ? 0 : 1, ntriv);
        }
        else LOG("# pasek przy osi: winding niejednoznaczny\n");
    }
    {   /* zera typu Davenporta-Heilbronna (Re s > 1) wewnatrz prostokata: dla Z_Q zawsze 0 (krok 1) */
        long ndh = 0; for (i = 0; i < noff; i++) if (offz[i].re > 1.0 + 1e-9) ndh++;
        LOG("# pary zer z Re s > 1 (typ Davenporta-Heilbronna, liczone w N_off): %ld\n", ndh);
    }

    LOG("# ewaluacji Z_Q: %ld, czas %lds\n", nevals, (long) (time(NULL) - t0));
    if (sur2) LOG("# sur2: kule wprost bez 0: %ld; forma sredniowartosciowa (tylko gdy kula wprost zawiera 0): %ld wywolan (punkt + kula z pochodna), w tym %ld z kula bez 0; niezgodnych kresow: %ld; odbic Re < 1/2: %ld\n",
                  sur2_cn_plain, sur2_cn, sur2_cn_gain, sur2_cn_disjoint, sur2_nrefl);
    if (guard_on) LOG("# straznik szerokich kul: %ld trafien\n", guard_hits);

    /* CSV */
    sprintf(fn, "out/zq_cert_D%s_T%g%s_zeros.csv", Dstr, T, sfx);
    {
        FILE *fz = fopen(fn, "w");
        fprintf(fz, "typ,re,im,err,cert\n");
        for (i = 0; i < non; i++)
            fprintf(fz, "on,0.5,%.12f,%.3e,%d\n", 0.5 * (onz[i].tlo + onz[i].thi), 0.5 * (onz[i].thi - onz[i].tlo), certified);
        for (i = 0; i < noff; i++)
        {
            fprintf(fz, "off,%.15f,%.15f,%.1e,%d\n", offz[i].re, offz[i].im, offz[i].eps, offz[i].cert);
            fprintf(fz, "off,%.15f,%.15f,%.1e,%d\n", 1.0 - offz[i].re, offz[i].im, offz[i].meps, offz[i].mcert);
        }
        fclose(fz);
    }
    if (flog) fclose(flog);
    return certified ? 0 : 2;
}

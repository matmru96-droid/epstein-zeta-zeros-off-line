# Oszacowania Lipschitza dla ewaluatora z obróconym konturem (SZKIC, 20.10.2026)

Kontekst. Dla formy Q(m,n) = m² + λ²n² funkcja Λ(s) (uzupełniona Z_Q) jest liczona jako

  Λ(s) = Σ' (πQ)^{−s} Γ(s, πQ e^{iφ}) + λ^{−1} Σ' (πQ*)^{s−1} Γ(1−s, πQ* e^{−iφ}) + e^{iφ(s−1)}/(λ(s−1)) − e^{iφ s}/s,

gdzie Q* = m² + n²/λ², φ = π/2 − δ ∈ (0, π/2), C := cos φ > 0, Γ(a, z) = ∫_z^{∞ e^{i arg z}} w^{a−1} e^{−w} dw
(całka po promieniu arg w = arg z = ±φ). Sumy Σ' po (m,n) ≠ (0,0); wyrazy w pudle |m| ≤ Bm, |n| ≤ Bn
liczone jawnie, reszta oszacowana (ogon).

Cel. Dla s w prostokącie S = [slo, shi] × i[tlo, thi] (kula Arb) chcemy kres górny M ≥ sup_{s∈S} |Σ'_pudło d/ds [(πQ)^p Γ(a, z)]|,
żeby zapisać Λ(S) ⊂ Λ(m) + |s − m|·M·D(0,1) (m = środek; Λ holomorficzna, S wypukły).

Oznaczenia dla jednego wyrazu: R = πQ > 0 (albo πQ*), z = R e^{±iφ}, |z| = R, Re z = CR.
Suma 1: a = s, p = −s. Suma 2: a = 1 − s, p = s − 1. W obu: Re a ∈ [xmin, xa], |Im a| ∈ [T0, T1] = [tlo, thi]
(suma 1: Im a = t; suma 2: Im a = −t, arg z = −φ), i w obu e^{−Im a · arg z} = e^{−tφ} ≤ E := e^{−T0 φ}.
Zakładamy T0 > 0. Pochodna d/ds = ± d/da, więc |d/ds[(πQ)^p Γ(a,z)]| ≤ |(πQ)^p| · (|log R| · |Γ(a,z)| + |∂_a Γ(a,z)|),
gdzie |(πQ)^p| = R^{Re p} ≤ R^{pmax} dla R ≥ 1, ≤ R^{pmin} dla R < 1 (pmax, pmin = kresy Re p na S).

Wzór podstawowy (parametryzacja promienia w = ρ e^{±iφ}, ρ ≥ R):
  |Γ(a,z)| ≤ ∫_R^∞ ρ^{Re a − 1} e^{−Cρ} dρ · e^{−tφ},         (P1)
  |∂_a Γ(a,z)| ≤ ∫_R^∞ ρ^{Re a − 1} (|log ρ| + φ) e^{−Cρ} dρ · e^{−tφ}   (|log w| ≤ |log ρ| + φ).   (P2)

## 1. Oszacowanie zgrubne (dowolne R)
Niech I(xlo, xhi; ε_lo, ε_hi) := kres górny po x ∈ [xlo, xhi] całki ∫_R^∞ ρ^{x−1+ε} e^{−Cρ} dρ, z ε = ε_lo na [R,1)
i ε = ε_hi na [max(R,1), ∞):
  R ≥ 1:  I = C^{−(xhi+ε_hi)} Γ(xhi+ε_hi, CR)                  (ρ ≥ 1 ⇒ ρ^{x−1} rosnące w x)
  R < 1:  I = C^{−(xlo+ε_lo)} [Γ(xlo+ε_lo, CR) − Γ(xlo+ε_lo, C)] + C^{−(xhi+ε_hi)} Γ(xhi+ε_hi, C)
          (na [R,1): ρ^{x−1} malejące w x ⇒ kres przy xlo).
Wtedy  V_c = E · I(xmin, xa; 0, 0),
       D_c = E · [φ · I(xmin, xa; 0, 0) + 4 · I(xmin, xa; −¼, +¼)],
korzystając z |log ρ| ≤ 4ρ^{1/4} dla ρ ≥ 1 oraz |log ρ| = log(1/ρ) ≤ 4ρ^{−1/4} dla ρ ∈ (0,1)
(log x ≤ 4 x^{1/4} dla x ≥ 1, bo log x = 4 log x^{1/4} ≤ 4 (x^{1/4} − 1)).

## 2. Mały |z| (wymaga T0 ≥ 1)
Przesunięcie n := 0, gdy xmin > 0, inaczej n := ⌊−xmin⌋ + 1, tak że xm := xmin + n > 0, xM := xa + n.
Z Γ(a, z) = (Γ(a+1, z) − z^a e^{−z})/a (całkowanie przez części) iterowane n razy:
  Γ(a,z) = Γ(a+n, z)/P_n − Σ_{j=0}^{n−1} z^{a+j} e^{−z}/P_{j+1},   P_j = a(a+1)…(a+j−1),  |P_j| ≥ T0^j   (|a+i| ≥ |Im a| ≥ T0).
Γ(a+n, z) = Γ(a+n) − γ(a+n, z), γ(b, z) = ∫_0^z w^{b−1} e^{−w} dw (po odcinku [0, z], Re b > 0):
  |γ(a+n, z)| ≤ e^{−tφ} ∫_0^R ρ^{Re a+n−1} dρ ≤ E · (1/xm + Rsup(xm, xM)/xM),
gdzie Rsup(lo, hi) := R^{hi} dla R ≥ 1, R^{lo} dla R < 1 (kres R^{x} po x ∈ [lo, hi]); użyto ∫_0^{min(R,1)} ρ^{xm−1} ≤ 1/xm
i ∫_1^R ρ^{xM−1} ≤ R^{xM}/xM (dla R ≥ 1).
  |∂_b γ(b, z)| ≤ e^{−tφ} ∫_0^R ρ^{Re b − 1} (|log ρ| + φ) dρ ≤ E · (1/xm² + φ/xm + [R ≥ 1]·(R^{xM}(log R + φ)/xM + 1/xM²)),
używając ∫_0^1 ρ^{x−1}(−log ρ) dρ = 1/x², ∫_1^R ρ^{x−1} log ρ dρ = R^x log R/x − (R^x − 1)/x² ≤ R^x log R/x + 1/x².
Niech G0 := sup_S |Γ(a+n)|, G1 := sup_S |Γ'(a+n)| = sup |ψ(a+n) Γ(a+n)| (liczone w Arb na kuli a+n).
  V_s = [G0 + E(1/xm + Rsup(xm,xM)/xM)]/T0^n + E e^{−CR} Σ_{j=0}^{n−1} Rsup(xmin+j, xa+j)/T0^{j+1}
  D_s = [G1 + E(1/xm² + φ/xm + [R≥1](R^{xM}(log R+φ)/xM + 1/xM²))]/T0^n + [G0 + E(1/xm + Rsup(xm,xM)/xM)] · n/T0^{n+1}
        + E e^{−CR} Σ_{j=0}^{n−1} Rsup(xmin+j, xa+j) · ((|log R| + φ)/T0^{j+1} + (j+1)/T0^{j+2}),
gdzie użyto |∂_a (1/P_j)| ≤ (1/|P_j|) Σ_{i<j} 1/|a+i| ≤ j/T0^{j+1}, |∂_a z^{a+j}| = |log z|·|z^{a+j}| ≤ (|log R| + φ)|z^{a+j}|,
|z^{a+j} e^{−z}| = R^{Re a + j} e^{−tφ} e^{−CR}.

## 3. Duży |z| (wymaga R > T1 i R ≥ 1)
Z Γ(a, z) = z^{a−1} e^{−z} + (a−1) Γ(a−1, z) iterowane k razy (k ≥ max(2, ⌈xa⌉), by Re(a−k) − 1 ≤ 0):
  Γ(a,z) = e^{−z} Σ_{j=0}^{k−1} z^{a−1−j} (a−1)_j + (a−1)_k Γ(a−k, z),  (a−1)_j := (a−1)(a−2)…(a−j), (a−1)_0 = 1.
  |(a−1)_j| ≤ A_j := Π_{i=1}^{j} sqrt(max(|xmin − i|, |xa − i|)² + T1²);  |∂_a (a−1)_j| ≤ A_j · j/T0  (|a − i| ≥ T0).
  |z^{a−1−j} e^{−z}| ≤ R^{xa−1−j} e^{−CR} e^{−tφ}  (R ≥ 1).
  |Γ(a−k, z)| ≤ e^{−tφ} ∫_R^∞ ρ^{xa−k−1} e^{−Cρ} dρ ≤ E R^{xa−k−1} e^{−CR}/C   (wykładnik ≤ 0, ρ ≥ R).
  |∂_a Γ(a−k, z)| ≤ E ∫_R^∞ ρ^{xa−k−1} (log ρ + φ) e^{−Cρ} dρ ≤ E R^{xa−k−1} e^{−CR} (log R + φ + 1/(CR))/C,
   bo ∫_R^∞ log ρ e^{−Cρ} dρ = log R e^{−CR}/C + ∫_R^∞ e^{−Cρ}/(Cρ) dρ ≤ (log R + 1/(CR)) e^{−CR}/C.
Z P_j := A_j/R^j:
  V_l(k) = E e^{−CR} R^{xa−1} [ Σ_{j<k} P_j + P_k/C ],
  D_l(k) = E e^{−CR} R^{xa−1} [ Σ_{j<k} P_j (log R + φ + j/T0) + P_k (k/T0 + log R + φ + 1/(CR))/C ],
i bierzemy min po k ∈ [max(2,⌈xa⌉), 120] (każde k daje poprawne oszacowanie).

## 4. Złożenie
  V := min(V_c, V_s, V_l), D := min(D_c, D_s, D_l)  (każde z osobna jest kresem górnym odpowiedniej wielkości),
  M_pudło = Σ_{pudło} mult · Rsup_p · (|log R| · V + D),  mult = 4 dla m,n > 0, 2 gdy jedno z nich = 0 (symetria znaków),
  M = M_pudło + M_ogon, M_ogon = zgrubny ogon pochodnej (zq_rot_dtail; czynnik (2 log πQ + φ + 1/(cQ)) e^{−cQ} ≤ e^{−cQ/2} g(Q_B)).
Wyrazy brzegowe e^{iφ(s−1)}/(λ(s−1)) − e^{iφ s}/s, π^s i 1/Γ(s) są liczone bezpośrednio na kuli s w Arb (bez Lipschitza).

## 5. Enklozura Taylora 3. rzędu (wersja użyta w kodzie, 20.10.2026 po południu)
Oszacowanie Lipschitza 1. rzędu (sekcje 1–4) traci wobec prawdziwej wielkości |Λ'| czynnik ~1/C ~ t/c (brak kasowania
oscylacji w całkach po promieniu; test: promień enklozury 10⁴·r przy t = 400 wobec 10²·r metody rodzajowej), więc zamiast
niego: L(s) := S1(s) + S2(s)/λ (sumy po pudle z ogonami; funkcja holomorficzna), S = prostokąt o środku m, r := max_{s∈S}|s − m|,
h := (max(rs, rt))/10 w kierunku większego promienia (rzeczywistym albo urojonym), więc m + h, m + 2h ∈ S.
  D1 := (−3 L(m) + 4 L(m+h) − L(m+2h)) / (2h),   D2 := (L(m) − 2 L(m+h) + L(m+2h)) / h²,
  M3 := kres górny sup_{s∈S} |L'''(s)| (sekcja 6).
Z wzoru Taylora z resztą całkową dla funkcji holomorficznej na odcinku [m, m+2h] ⊂ S:
  L(m+jh) = L(m) + jh L'(m) + (jh)² L''(m)/2 + ρ_j,  |ρ_j| ≤ |jh|³ M3/6,
stąd  |D1 − L'(m)| ≤ (4|ρ_1| + |ρ_2|)/(2h) ≤ (4/6 + 8/6) h² M3 / 2 = h² M3,
      |D2 − L''(m)| ≤ (2|ρ_1| + |ρ_2|)/h² ≤ (2/6 + 8/6) h M3 = (5/3) h M3.
Dla s ∈ S (u := s − m, |u| ≤ r):  L(s) = L(m) + L'(m) u + L''(m) u²/2 + ρ(u),  |ρ(u)| ≤ r³ M3/6, więc
  L(s) ∈ L(m) + D1 u + D2 u²/2 + Δ,   |Δ| ≤ M3 (r³/6 + r h² + (5/6) r² h) ≤ 0.26 M3 r³   (h ≤ r/10).
W Arb: u = kula o środku 0 i promieniach (rs, rt); D1 u + D2 u²/2 w arytmetyce kulowej; Δ jako promień (mag).

## 6. Kres k-tej pochodnej sumy (k = 3)
|d^k/ds^k [(πQ)^p Γ(a,z)]| ≤ R^{Re p} Σ_{i=0}^{k} C(k,i) |log R|^{k−i} |∂_a^i Γ(a,z)|  (Leibniz; ∂_s p = ±1, ∂_s a = ±1),
|∂_a^i Γ(a,z)| ≤ e^{−tφ} ∫_R^∞ ρ^{Re a−1} (|log ρ| + φ)^i e^{−Cρ} dρ (|log w| ≤ |log ρ| + φ na promieniu).
R ≥ 1: log ρ + φ ≤ L + 4(ρ/R)^{1/4}, L := log R + φ (bo log(ρ/R) ≤ 4(ρ/R)^{1/4}), więc dwumianowo
  |∂_a^i Γ| ≤ E Σ_{j≤i} C(i,j) L^{i−j} 4^j R^{−j/4} C^{−(xa+j/4)} Γ(xa + j/4, CR)     (ρ^{Re a−1} ≤ ρ^{xa−1}, ρ ≥ 1).
R < 1: na [R,1): |log ρ| + φ ≤ log(1/R) + φ i ρ^{Re a−1} ≤ ρ^{xmin−1}: wkład (log(1/R)+φ)^i C^{−xmin}[Γ(xmin, CR) − Γ(xmin, C)];
       na [1,∞): (φ + 4ρ^{1/4})^i i ρ^{xa−1}: wkład Σ_j C(i,j) φ^{i−j} 4^j C^{−(xa+j/4)} Γ(xa+j/4, C).
Ogon (poza pudłem): jak w sekcji 4 z czynnikiem (2 log πQ + φ + k/(cQ))^k, bo
  ∫_R^∞ (log ρ + φ)^i e^{−Cρ} dρ ≤ e^{−CR}/C (log R + φ + i/(CR))^i (indukcja przez części: ∫ = (L)^i e^{−CR}/C + (i/C)∫(…)^{i−1} e^{−Cρ}/ρ,
  a 1/ρ ≤ 1/R), i Σ_i C(k,i)(log R)^{k−i}(log R + φ + i/(CR))^i ≤ (2 log R + φ + k/(CR))^k;
  e^{−cQ}(2 log πQ + φ + k/(cQ))^k ≤ e^{−cQ/2} g_k(Q_B) dla Q ≥ Q_B, g_k(Q) := e^{−cQ/2}(…)^k malejąca, gdy c Q_B ≥ 2k.

## 7. Kres łączny wyrazu (zaostrzenie z recenzji 20.10; wersja użyta w kodzie dla M3)
W obu sumach p = −a (suma 1: a = s, p = −s; suma 2: a = 1 − s, p = s − 1). Podstawienie w = R u e^{±iφ} daje
  F(a) := (πQ)^{−a} Γ(a, R e^{±iφ}) = e^{±iφa} ∫_1^∞ u^{a−1} e^{−R e^{±iφ} u} du,
więc dla a w prostokącie (Re a ≤ xa, |Im a| ≥ T0, znaki Im a i arg z zgodne — dla Im s < 0 używamy sprzężenia)
  |d^k F/da^k| ≤ E ∫_1^∞ u^{xa−1} (φ + log u)^k e^{−κu} du,   E = e^{−T0 φ}, κ = C R,
bo |e^{±iφa}| = e^{∓φ Im a} = e^{−tφ} ≤ E, |u^{a−1}| = u^{Re a − 1} ≤ u^{xa−1} (u ≥ 1), |log(R u e^{±iφ}) − log R| = |log u ± iφ| ≤ log u + φ.
Z log u ≤ 4u^{1/4} (u ≥ 1): (φ + log u)^k ≤ Σ_j C(k,j) φ^{k−j} 4^j u^{j/4}, zatem
  |d^k F/da^k| ≤ E Σ_{j=0}^{k} C(k,j) φ^{k−j} 4^j κ^{−(xa+j/4)} Γ(xa + j/4, κ).
Bez czynnika log R, bez R^{Re p} i bez podziału R ≷ 1 (poprzednia wersja z regułą Leibniza i |log R|^{k−i} była 2–36× luźniejsza
dla pierwszej pochodnej; dla trzeciej odpowiednio więcej). Dla κ ≥ 1 zamknięta postać Γ(x, κ) ≤ κ^{x−1} e^{−κ} Σ_{j≤n} ∏_{i≤j}(x−i)/κ^j,
n = max(0, ⌈x−1⌉); dla κ < 1 Γ rzeczywista w Arb. Ogon (poza pudłem) jak w sekcji 6 (luźniejszy, ale pomijalny).
Uwagi recenzji (20.10, trzech agentów; sekcje 1–4 nieobalone, kontrole numeryczne mpmath: 0 naruszeń w ~2500 konfiguracjach):
warunek c Q_B ≥ 2k w ogonie (w kodzie: inaczej kres = ∞); warunek zgodnych znaków (sprzężenie dla Im s < 0, w kodzie zq_irr_eval);
czynnik 1/λ przy sumie 2 (w kodzie: promień sumy 2 dzielony przez λ); dla λ < 1 byłby konieczny jawnie (w projekcie λ² ≥ 1).

## 8. Dowolna forma całkowita Q = a m² + b mn + c n² (20.10.2026 III; SZKIC, bez sprawdzenia przez człowieka)
Niech A = [[a, b/2], [b/2, c]] (Q(x) = xᵀAx), det A = ac − b²/4 = |D|/4, λ := √det A = √|D|/2. Transformacja theta
(Poisson dla siatki ℤ²): θ_Q(u) = (1/(λu)) θ_{Q*}(1/u), gdzie Q*(x) = xᵀA⁻¹x = (4/|D|)(c m² − b mn + a n²) (forma dualna;
forma diagonalna: λ = √λ², Q* = m² + n²/λ²). Wzór na Λ(s) z nagłówka (sekcja „Kontekst”) obowiązuje bez zmian z tym λ i Q*;
wyprowadzenie (podział konturu w u₀ = e^{iφ}, podstawienie v = 1/u na odcinku [0, u₀]) nie korzysta z postaci Q.
Równanie funkcyjne: forma (c, −b, a) jest równoważna (a, b, c) ((m, n) → (n, −m)), więc Z_{Q*}(s) = (|D|/4)^s Z_Q(s)
i Λ_Q(s) = Λ_Q(1 − s) dla Λ_Q(s) = (√|D|/2π)^s Γ(s) Z_Q(s) (ZNANE; w kodzie (Z2) w zq_cert.c).
Symetria siatki: dla b ≠ 0 tylko Q(−x) = Q(x), więc suma po (m, n) ≠ 0 = 2 · suma po półpłaszczyźnie {n ≥ 1} ∪ {n = 0, m ≥ 1}.
Pudło = ELIPSA Q ≤ Q_B (forma) i Q* ≤ Q_B (dualna); zakres m przy ustalonym n z nierówności kwadratowej (rachunek w double
z marginesem ±1, przynależność sprawdzana dokładnie w arytmetyce całkowitej). Wyrazy: Q całkowite (dokładne w arb),
Q* = 4Q'/|D| z Q' = (c, −b, a) (iloraz w arb, kula). Dla D = −56 forma główna (1, 0, 14) jest diagonalna (r14.0); dla h = 3
(D = −23, −31, −59) formy główne (1, 1, 6), (1, 1, 8), (1, 1, 15).

LEMAT (liczba punktów siatki). Dla dodatnio określonej Q na ℝ² i X ≥ 0:
  N(X) := #{x ∈ ℤ² : Q(x) ≤ X} ≤ (π/√det A)(√X + ρ)²,   ρ := sup_{|y₁|,|y₂| ≤ 1/2} √Q(y) ≤ √((a + |b| + c)/4).
Dowód: kwadraty x + [−1/2, 1/2]² wokół punktów x z Q(x) ≤ X są rozłączne, mają pole 1 i leżą w elipsie Q ≤ (√X + ρ)²,
bo √Q jest normą (nierówność trójkąta: √Q(x + y) ≤ √Q(x) + √Q(y) ≤ √X + ρ); pole tej elipsy to π(√X + ρ)²/√det A. ∎
Stałe: forma: K := π/√det A = 2π/√|D|, ρ² ≤ (a + |b| + c)/4; dualna: det A⁻¹ = 4/|D|, K* = π√|D|/2, współczynniki
(4c, −4b, 4a)/|D|, więc ρ*² ≤ (a + |b| + c)/|D|. (W kodzie K i ρ mnożone przez 1.0001.)

OGON (zamiast iloczynów ogonów gaussowskich z sekcji „Kontekst”): dla c > 0 (c = cf · π cos φ)
  Σ_{Q(x) > X} e^{−cQ(x)} = ∫_{(X,∞)} e^{−cY} dN(Y) = ∫_X^∞ c e^{−cY} (N(Y) − N(X)) dY ≤ ∫_X^∞ c e^{−cY} N(Y) dY
  ≤ K e^{−cX} [X + 1/c + 2ρ(√X + 1/(2c√X)) + ρ²],
używając N(Y) ≤ K(Y + 2ρ√Y + ρ²), ∫_X^∞ c e^{−cY} Y dY = e^{−cX}(X + 1/c), √Y ≤ √X + (Y − X)/(2√X) dla Y ≥ X oraz
∫_X^∞ c e^{−cY} dY = e^{−cX}. Wyraz z Q > X ma moduł ≤ (πX)⁻¹ e^{−tφ} e^{−cQ}/cos φ (dla ex = Re a − 1 ≤ 0; dla ex > 0 mnożnik
(1 − ex/(cX))⁻¹, jak w zq_rot_tail), stąd ogon sumy po Q > X ≤ (πX)⁻¹ e^{−tφ} (cos φ)⁻¹ [·(1 − ex/(cX))⁻¹] · K e^{−cX} [ … ] · 1.5.
Ogon k-tej pochodnej: ten sam czynnik g_k(Q_B) co w sekcji 6, z sumą Σ_{Q > X} e^{−cQ/2} z lematu (cf = 1/2). Kres M3 po elipsie
jak w sekcji 7 (krotność 2 zamiast 4/2). Kod: zq_rot_sum_abc, zq_rot_tail_abc, zq_rot_dtailk_abc, zq_rot_dboxk_abc w kod/zq_rot.h.

## 9. Poprawka w ogonie pochodnej przy ex > 0 (20.10.2026 III)
W sekcji 6 oszacowanie ∫_R^∞ ρ^{Re a − 1} (log ρ + φ)^i e^{−Cρ} dρ ≤ e^{−CR}/C · (log R + φ + i/(CR))^i zakłada Re a − 1 ≤ 0.
Dla ex = Re a − 1 > 0 zamiana ρ^{ex} ≤ R^{ex} e^{ex(ρ/R − 1)} daje w całkowaniu przez części stałą C' = C − ex/R zamiast C:
  ∫_R^∞ ρ^{ex} (log ρ + φ)^i e^{−Cρ} dρ ≤ R^{ex} e^{−CR}/C' · (log R + φ + i/(C'R))^i   (C'R = cQ − ex > 0),
więc w czynniku g_k należy użyć k/(cQ_B − ex) zamiast k/(cQ_B) (wyrażenie malejące w Q, warunek cQ_B ≥ 2k bez zmian, bo
F ≥ 2 log πQ nadal); mnożnik 1/(1 − ex/(cQ)) = C/C' wchodzi przez zq_rot_tail (z cf = 1/2: konserwatywnie większy).
Poprawka wprowadzona do obu ścieżek (diagonalnej i (a,b,c)) w kod/zq_rot.h. Różnica wobec wersji z pilota P5 (binarka
kod/zq_cert_irr z 11:19, k/(cQ_B)): przy cQ_B ≥ 50 i ex ≤ 2.5 wynosi < 10⁻³ względnie, w granicach marginesu 1.01 w g_k —
certyfikaty pilota pozostają ważne pod tym warunkiem (sprawdzić w dzienniku pilota: cQ_B = target + 2π cos φ ≥ (prec + 10) ln 2 ≈ 51).

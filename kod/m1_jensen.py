# -*- coding: utf-8 -*-
"""
M1-BJ (model zerowy, B §5; P1a): model losowy Bohra–Jessena dla stałych c(σ1,σ2) z twierdzeń Lee 2014 / Gonek–Lee.

Model: p^{−it} → e^{iφ_p}, φ_p niezależne, jednostajne na [0,2π), WSPÓLNE dla wszystkich składowych
(to jest model losowy z Gonek–Lee; różni się od M1-RM, gdzie składowe są niezależne):
  Z_rand(σ) = (w/h) [ Σ_{χ rzecz.} Π_p (1 − χ_{d1}(p)X_p)^{−1}(1 − χ_{d2}(p)X_p)^{−1} + 2 Σ_{pary ψ} Π_p F_ψ(p, X_p) ],
  X_p = p^{−σ} e^{iφ_p};  F_ψ(p) = (1 − a_p X + X²)^{−1} (p rozkłada się, a_p = ψ(𝔭)+ψ(𝔭̄)), (1 − X²)^{−1} (p bezwładne),
  (1 − ψ(𝔭)X)^{−1} (p rozgałęzione). Klasa 𝔭 z formy zredukowanej przedstawiającej p.
Funkcja Jensena φ(σ) = E log|Z_rand(σ)| (wypukła). Jessen–Tornehave (ZNANE, z pamięci — SPRAWDZIĆ):
  #{ρ : σ1 < Re ρ < σ2, 0 < Im ρ ≤ T} ~ (T/2π)(φ'(σ2) − φ'(σ1)),
więc c⁺(σ1) := lim N(Re ρ > σ1, 0 < Im ρ ≤ T)/T = −φ'(σ1)/(2π)  (φ'(∞) = 0).
Kontrola: h = 1 ⇒ φ(σ) = log w (E log|1 − rX| = 0 dla r < 1) ⇒ c⁺ ≡ 0.
Pochodna liczona analitycznie: φ'(σ) = E Re[ Σ_j w_j F_j G_j / Σ_j w_j F_j ],  G_j = ∂_σ log F_j.
Obcięcie iloczynu Eulera przy p ≤ P: błąd dla σ bliskich 1/2 (wariancja ogona ~ P^{1−2σ}/((2σ−1) log P)).

Użycie: python kod/m1_jensen.py [S=40000] [P=20000] [seed=20261015] [test | lista_form,np. -20,-24 [tag]]
Scalanie części: python kod/m1_jensen.py scal  →  out/m1_jensen.json z out/m1_jensen_cz*.json
Wyjście: out/m1_jensen.txt, out/m1_jensen.json. UTF-8.
"""
import sys, time, json, math
import numpy as np
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, "kod")
from m1_model import reduced_forms, genus_pairs, structure, FORMY

SIGMAS = [0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5]
CHUNK = 2000


def primes_upto(P):
    s = np.ones(P + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(P ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def kronecker(d, p):
    """Symbol Kroneckera (d/p) dla p pierwszego, d wyróżnik fundamentalny."""
    if p == 2:
        if d % 2 == 0:
            return 0
        return 1 if d % 8 in (1, 7) else -1
    if d % p == 0:
        return 0
    return 1 if pow(d % p, (p - 1) // 2, p) == 1 else -1


def class_of_primes(D, primes):
    """Dla każdego p: indeks formy zredukowanej przedstawiającej p (−1: bezwładne). Formy Q i Q^{-1} przedstawiają
    te same liczby — indeks pierwszej z nich."""
    forms = reduced_forms(D)
    P = int(primes[-1])
    rep = -np.ones(P + 1, dtype=int)
    for idx, (a, b, c) in enumerate(forms):
        ymax = int(math.isqrt(int(4 * a * P / (-D)))) + 1
        xmax = int(math.isqrt(int(4 * c * P / (-D)))) + 1
        xs = np.arange(-xmax, xmax + 1)
        for y in range(0, ymax + 1):
            v = a * xs * xs + b * xs * y + c * y * y
            v = v[(v >= 2) & (v <= P)]
            mask = rep[v] < 0
            rep[v[mask]] = idx
    cls = rep[primes]
    for p, k in zip(primes, cls):          # kontrola: p rozkłada się lub rozgałęzia ⇔ (D/p) ≥ 0
        kr = kronecker(D, int(p))
        assert (kr >= 0) == (k >= 0), (D, p, kr, k)
    return forms, cls


def form_order_data(D):
    """a_p = ψ(𝔭)+ψ(𝔭̄) jako funkcja klasy formy przedstawiającej p; ψ(𝔭) dla p | D.
    Obsługa: h = 3 (ψ rzędu 3), h = 4 cykliczna (ψ rzędu 4)."""
    forms = reduced_forms(D)
    h = len(forms)
    princ = [i for i, (a, b, c) in enumerate(forms) if a == 1][0]
    ambig = [i for i, (a, b, c) in enumerate(forms) if (b == 0 or abs(b) == a or a == c) and i != princ]
    if h == 3:
        a_split = {i: (2.0 if i == princ else -1.0) for i in range(h)}
        a_ram = {i: 1.0 for i in range(h)}
    elif h == 4 and len(ambig) == 1:          # Z/4: klasy 1, g, g², g³; g² = jedyna niegłówna dwuznaczna
        a_split = {i: (2.0 if i == princ else (-2.0 if i == ambig[0] else 0.0)) for i in range(h)}
        a_ram = {i: (1.0 if i == princ else -1.0) for i in range(h)}
    else:
        return None
    return a_split, a_ram


def scal():
    import glob
    res = None
    for fn in sorted(glob.glob("out/m1_jensen_cz*.json")):
        j = json.load(open(fn, encoding="utf-8"))
        if res is None:
            res = j
        else:
            res.update({k: v for k, v in j.items() if k != "meta"})
    json.dump(res, open("out/m1_jensen.json", "w", encoding="utf-8"), ensure_ascii=False)
    with open("out/m1_jensen.txt", "w", encoding="utf-8") as f:
        for fn in sorted(glob.glob("out/m1_jensen_cz*.txt")):
            f.write(open(fn, encoding="utf-8").read())
    print("scalono", sorted(res.keys()))


def main():
    if "scal" in sys.argv:
        return scal()
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    P = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261015
    test = "test" in sys.argv
    forms = [-4, -20, -23] if test else FORMY
    tag = ""
    if len(sys.argv) > 4 and "," in sys.argv[4] + ",":
        forms = [int(x) for x in sys.argv[4].split(",") if x]   # podzbiór form, np. "-20,-24,-84"
        tag = "_" + sys.argv[5] if len(sys.argv) > 5 else "_" + sys.argv[4].replace(",", "_")
    primes = primes_upto(P)
    pf = primes.astype(float)
    logp = np.log(pf)
    t0 = time.time()
    res = {"meta": dict(S=S, P=P, seed=seed, sigmas=SIGMAS, numpy=np.__version__, data="2026-10-15")}
    lines = ["# M1-BJ: model Bohra–Jessena (kod/m1_jensen.py): φ(σ) = E log|Z_rand(σ)|, c⁺(σ) = −φ'(σ)/(2π)",
             "# = przewidywana liczba zer z Re ρ > σ, 0 < Im ρ ≤ T, podzielona przez T (Lee 2014 Tw. 1.3: cT + o(T)).",
             "# S=%d próbek, iloczyn Eulera p ≤ %d, wspólne fazy. Kolumny: σ, φ(σ), c⁺(σ) ± se" % (S, P)]
    for D in forms:
        h, pairs, npairs = structure(D)
        comps = []
        for (d1, d2) in pairs:
            comps.append(("real", 1.0, np.array([kronecker(d1, int(p)) for p in primes], float),
                          np.array([kronecker(d2, int(p)) for p in primes], float)))
        if npairs:
            od = form_order_data(D)
            assert od is not None and npairs == 1, (D, h)
            fr, cls = class_of_primes(D, primes)
            a_split, a_ram = od
            ap = np.zeros(len(primes))
            typ = np.zeros(len(primes), int)   # 0 bezwładne, 1 rozkłada się, 2 rozgałęzione
            for i, p in enumerate(primes):
                if D % int(p) == 0:
                    typ[i] = 2; ap[i] = a_ram[cls[i]]
                elif cls[i] >= 0:
                    typ[i] = 1; ap[i] = a_split[cls[i]]
            comps.append(("hecke", 2.0, ap, typ))
        rng = np.random.default_rng(seed)
        phi = np.zeros(len(SIGMAS)); dphi = np.zeros(len(SIGMAS)); dphi2 = np.zeros(len(SIGMAS))
        done = 0
        while done < S:
            n = min(CHUNK, S - done)
            ph = np.exp(1j * rng.uniform(0, 2 * np.pi, size=(n, len(primes))))
            for k, sg in enumerate(SIGMAS):
                X = ph * (pf ** (-sg))[None, :]
                tot = np.zeros(n, complex); totG = np.zeros(n, complex)
                for comp in comps:
                    if comp[0] == "real":
                        _, w, c1, c2 = comp
                        f1 = 1.0 - c1[None, :] * X; f2 = 1.0 - c2[None, :] * X
                        logF = -(np.log(f1).sum(axis=1) + np.log(f2).sum(axis=1))
                        G = (-(c1[None, :] * X * logp[None, :] / f1) - (c2[None, :] * X * logp[None, :] / f2)).sum(axis=1)
                    else:
                        _, w, ap, typ = comp
                        X2 = X * X
                        loc = np.where(typ[None, :] == 1, 1.0 - ap[None, :] * X + X2,
                                       np.where(typ[None, :] == 0, 1.0 - X2, 1.0 - ap[None, :] * X))
                        dloc = np.where(typ[None, :] == 1, ap[None, :] * X * logp[None, :] - 2 * X2 * logp[None, :],
                                        np.where(typ[None, :] == 0, 2 * X2 * logp[None, :], ap[None, :] * X * logp[None, :]))
                        logF = -np.log(loc).sum(axis=1)
                        G = -(dloc / loc).sum(axis=1)   # dloc = ∂_σ loc (∂_σ X = −X log p); ∂_σ log F = −Σ ∂_σ loc/loc
                    F = w * np.exp(logF)
                    tot += F; totG += F * G
                phi[k] += np.log(np.abs(tot)).sum()
                val = np.real(totG / tot)
                dphi[k] += val.sum(); dphi2[k] += (val * val).sum()
            done += n
        phi /= S; dphi /= S
        se = np.sqrt(np.maximum(dphi2 / S - dphi ** 2, 0) / S)
        cplus = -dphi / (2 * np.pi); cse = se / (2 * np.pi)
        res[str(D)] = dict(h=h, pairs=pairs, npairs=npairs, phi=phi.tolist(), cplus=cplus.tolist(), cplus_se=cse.tolist())
        lines.append("")
        lines.append("## D = %d (h = %d): pary %s, pary zespolone %d" % (D, h, pairs, npairs))
        for k, sg in enumerate(SIGMAS):
            lines.append("σ = %.2f  φ = %9.5f  c⁺ = %.5f ± %.5f" % (sg, phi[k], cplus[k], cse[k]))
        print("\n".join(lines[-len(SIGMAS) - 1:]), "czas %.0f s" % (time.time() - t0), flush=True)
    lines.append("")
    lines.append("# czas: %.0f s" % (time.time() - t0))
    res["meta"]["czas_s"] = time.time() - t0
    suffix = ("_test" if test else "") + tag
    with open("out/m1_jensen%s.txt" % suffix, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open("out/m1_jensen%s.json" % suffix, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False)


if __name__ == "__main__":
    main()

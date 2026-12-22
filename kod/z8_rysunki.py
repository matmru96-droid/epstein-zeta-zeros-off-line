# -*- coding: utf-8 -*-
"""
z8_rysunki.py — rysunki artykułu (artykul/rys/*.pdf) z out/z7_tabele.json (wynik kod/z7_analiza.py; bez nowych statystyk).
Etykiety osi i legendy tylko symbolami (|D|, κ, f, 𝓔∪𝓒, 𝓝), więc ten sam plik służy wersji PL i EN.
rys_kappa.pdf: κ = r − r_RM wobec |D| (słupki = σ_z2), panel (a) cały zakres, panel (b) powiększenie;
rys_f.pdf: odsetek zer poza prostą f wobec |D| (słupki = σ_z2) i przewidywanie M1-RM f_RM (krzyżyki).
Paleta: sloty 1–2 z zwalidowanej palety skilla dataviz (niebieski #257de0, pomarańczowy #f47230; ≤ 3 odcienie dla wykresu punktowego)
oraz dodatkowe kodowanie kształtem znacznika (koło / kwadrat); powierzchnia biała (druk).
Użycie: .venv\\Scripts\\python.exe kod/z8_rysunki.py [json=out/z7_tabele.json] [out=artykul/rys]
"""
import sys, os, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OPT = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
JSON = OPT.get("json", "out/z7_tabele.json"); OUT = OPT.get("out", "artykul/rys")
os.makedirs(OUT, exist_ok=True)
F = json.load(open(JSON, encoding="utf-8"))["formy"]
plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "mathtext.default": "regular"})
INK, GRID = "#191919", "#e0e0e0"
STYL = {"E+C": dict(c="#257de0", m="o", lab=r"$\mathcal{E}\cup\mathcal{C}$"), "N": dict(c="#f47230", m="s", lab=r"$\mathcal{N}$")}
def zbior(f): return "N" if f["zbior"] == "P9" else "E+C"
mod = {D: f for D, f in F.items() if f["h"] >= 2}

def punkty(pole_y, pole_se, ax, ylim=None):
    for g, st in STYL.items():
        ds = [D for D, f in mod.items() if zbior(f) == g]
        x = [abs(int(D)) for D in ds]; y = [mod[D][pole_y] for D in ds]; e = [mod[D][pole_se] for D in ds]
        ax.errorbar(x, y, yerr=e, fmt=st["m"], color=st["c"], ms=4.2, mec="white", mew=0.5, elinewidth=0.8, capsize=1.5, label=st["lab"], zorder=3)
    ax.set_xscale("log"); ax.grid(True, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
    ax.set_xlabel(r"$|D|$")
    if ylim: ax.set_ylim(*ylim)

# --- rys_kappa ---
fig, (a, b) = plt.subplots(1, 2, figsize=(6.3, 2.6), constrained_layout=True)
punkty("kappa", "se_r", a); a.axhline(0, color=INK, lw=0.6, zorder=2); a.set_ylabel(r"$\kappa$")
for D in ("-840", "-5460"):
    a.annotate(D.replace("-", "\u2212"), (abs(int(D)), mod[D]["kappa"]), textcoords="offset points", xytext=(-4, 4), ha="right", fontsize=7, color=INK)
a.legend(loc="upper left", frameon=False, handlelength=1, borderaxespad=0.2); a.set_title("(a)", loc="left", fontsize=8)
punkty("kappa", "se_r", b, ylim=(-0.03, 0.09)); b.axhline(0, color=INK, lw=0.6, zorder=2); b.set_ylabel(r"$\kappa$"); b.set_title("(b)", loc="left", fontsize=8)
fig.savefig(os.path.join(OUT, "rys_kappa.pdf"))

# --- rys_f ---
fig, ax = plt.subplots(figsize=(4.4, 2.8), constrained_layout=True)
punkty("f", "se_f", ax)
ax.plot([abs(int(D)) for D in mod], [mod[D]["f_RM"] for D in mod], "x", color="#666666", ms=4, mew=0.9, zorder=2, label=r"$f_{\mathrm{RM}}$")
ax.set_ylabel(r"$f$"); ax.set_ylim(0, 0.34); ax.legend(loc="lower left", frameon=False, handlelength=1, ncol=3, borderaxespad=0.2)
fig.savefig(os.path.join(OUT, "rys_f.pdf"))
print("OK:", sorted(os.listdir(OUT)))

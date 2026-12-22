# Zeros of Epstein zeta functions off the critical line — data and code

Data, source code and manuscript for the preprint

> M. Mrugała, *Zeros of Epstein zeta functions off the critical line: a certified numerical study of asymptotics and a test of the Bombieri–Hejhal model* (December 2026).

Archived version: Zenodo, DOI [10.5281/zenodo.25541798](https://doi.org/10.5281/zenodo.25541798).

**Read this first.** The computations, the analysis and the text were prepared with an AI assistant (Claude models, Anthropic). No human has independently checked the code, the derivations, the results or the text. "Certificate" means the rigor of the program's interval (ball) arithmetic, not a human-verified proof. The results say nothing about the zeros of the Riemann zeta function.

## Contents

| Path | What |
|---|---|
| `artykul/` | Manuscript: `article_en.tex` / `article_en.pdf` (English), `artykul_pl.tex` / `artykul_pl.pdf` (Polish), shared bibliography `literatura.tex`, generated tables `tabele/`, figures `rys/` |
| `kod/` | Source code: certifying program `zq_cert.c` with its headers (C, FLINT/Arb), PARI/GP verification scripts, analysis and table/figure generators (`z7_analiza.py`, `z8_tex_tabele.py`, `z8_rysunki.py`), null models (`m1_model.py` and related), surrogate comparison (`m2_porownaj.py`), run scripts |
| `out/` | Results: lists of zeros (`zq_cert_D…_T…_zeros.csv`, columns `typ,re,im,err,cert`), certificate logs (`zq_cert_D….txt`, `log_cert_….txt`), PARI verification (`z3_pari_wer_….txt`), surrogate comparisons (`m2_porownanie_….txt`), analysis output (`z7_tabele….json`, `.txt`) |

File names and code comments are in Polish (`kod` = code, `out` = output, `artykul` = paper, `tabele` = tables, `rys` = figures, `sur` = surrogate).

## Counting convention

Zeros are counted in the rectangle `[1−σ_R, σ_R] × [0.05, T]`; a zero ρ off the line and its mirror `1−conj(ρ)` count as two zeros; zeros in the strip `|Im s| < 0.05` are reported separately (`N_0`). Details: Section 2.2 of the paper.

## Reproducing

Environment used: Ubuntu 26.04 (WSL2 and a rented x86 server), gcc 15.2, FLINT 3.4.0 (`libflint-dev`), PARI/GP 2.17.3; Python 3.12 with numpy 1.26.4, scipy 1.17.1, mpmath 1.3.0, matplotlib 3.10.9; TeX Live 2025.

Run everything from the repository root (paths in the code are relative to it).

```
gcc -O2 -w -o kod/zq_cert kod/zq_cert.c -lflint -lmpfr -lgmp -lm   # certifying program
python kod/z7_analiza.py                                           # statistics for the band (100, 1000]
python kod/z7_analiza.py T=10000 a=1000 b=10000                    # band (1000, 10000], D = -20, -24
python kod/z8_tex_tabele.py                                        # LaTeX tables -> artykul/tabele/
python kod/z8_rysunki.py                                           # figures -> artykul/rys/
cd artykul && latexmk -pdf article_en.tex
```

The header comment of `kod/zq_cert.c` describes the modes and arguments of the certifying program. A certificate run for one form up to T = 1000 takes from about 15 minutes to about 40 hours on one core.

## Known limitations

- The binary checkpoint files of the runs and the project's working notes are not included. The analysis scripts may print warnings about, or skip, inputs that are not part of this repository.
- The program does not test explicitly that the certified boxes around off-line zeros are pairwise disjoint; this was checked a posteriori on the lists published here (Appendix B of the paper).
- The shell scripts in `kod/` are job-queue helpers kept for completeness; they expect the original directory layout.
- Further limitations: Section 7 of the paper.

## License

Code (`kod/`): MIT. Data, text, tables and figures (`out/`, `artykul/`): CC BY 4.0. See `LICENSE`.

## Contact

Mateusz Mrugała (EngiLEAN AI, https://engileanai.com), matmru96@gmail.com

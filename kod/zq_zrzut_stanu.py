#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Zrzut stanu DZIALAJACEGO procesu kod/zq_cert (WSL, root) do pliku punktu kontrolnego
out/zq_stan_D<D>_T<T>.bin, czytelnego dla kod/zq_cert w trybie "wznow" / "cert" (18.10.2026).
Powod: zq_cert trzyma listy zer tylko w pamieci i zapisuje CSV dopiero na koncu; przebiegi
T = 10^4 (dni) musialy przezyc wylaczenie komputera. Czyta /proc/PID/mem w miejscach symboli
non, onz, noff, offz (adresy z `nm kod/zq_cert` + baza z /proc/PID/maps; binarka PIE, nie
strip-owana), proces na czas odczytu zatrzymany SIGSTOP i wznowiony SIGCONT.
Format pliku (x86-64, gcc): "ZQSTAN01", int32 etap, int32 non, int32 noff, int32 0,
non x onzero_t {double tlo, thi} (16 B), noff x offzero_t {double re, im, eps; int cert, mcert;
double meps} (40 B). Etap: 1 = po kroku 6, 2 = po kroku 7b (kandydaci kompletni; flagi cert
mowia, ktore pudelka juz certyfikowane).
Uzycie (WSL, z katalogu glownego): python3 kod/zq_zrzut_stanu.py PID etap [plik_wyjsciowy]
"""
import os, re, signal, struct, subprocess, sys, time

pid = int(sys.argv[1]); stage = int(sys.argv[2])
cmd = open("/proc/%d/cmdline" % pid, "rb").read().split(b"\0")
exe = cmd[0].decode(); D = int(cmd[1]); T = float(cmd[2])
out = sys.argv[3] if len(sys.argv) > 3 else "out/zq_stan_D%d_T%g.bin" % (D, T)
sym = {}
for line in subprocess.run(["nm", exe], capture_output=True, text=True).stdout.splitlines():
    p = line.split()
    if len(p) == 3 and p[2] in ("non", "onz", "noff", "offz"): sym[p[2]] = int(p[0], 16)
assert len(sym) == 4, sym
base = None
for line in open("/proc/%d/maps" % pid):
    if exe.split("/")[-1] in line:
        base = int(line.split("-")[0], 16); break
assert base is not None
os.kill(pid, signal.SIGSTOP); time.sleep(0.2)
try:
    with open("/proc/%d/mem" % pid, "rb") as mem:
        def rd(addr, n): mem.seek(addr); return mem.read(n)
        non = struct.unpack("<i", rd(base + sym["non"], 4))[0]
        noff = struct.unpack("<i", rd(base + sym["noff"], 4))[0]
        onz = struct.unpack("<Q", rd(base + sym["onz"], 8))[0]
        offz = struct.unpack("<Q", rd(base + sym["offz"], 8))[0]
        on_raw = rd(onz, 16 * non) if non else b""
        off_raw = rd(offz, 40 * noff) if noff else b""
finally:
    os.kill(pid, signal.SIGCONT)
# kontrola spojnosci
ncert = 0; bad = 0
for i in range(noff):
    re_, im_, eps, cert, mcert, meps = struct.unpack_from("<dddiid", off_raw, 40 * i)
    ncert += cert + mcert
    if not (0.5 < re_ < 3 and 0 < im_ <= T + 2): bad += 1
for i in range(non):
    tlo, thi = struct.unpack_from("<dd", on_raw, 16 * i)
    if not (0 < tlo <= thi <= T + 1e-6): bad += 1
with open(out, "wb") as f:
    f.write(b"ZQSTAN01" + struct.pack("<iiii", stage, non, noff, 0) + on_raw + off_raw)
print("PID %d (D=%d, T=%g): etap %d, na prostej %d, kandydatow (par) %d, certyfikowanych pudelek %d/%d, niepoprawnych rekordow %d -> %s (%d B)"
      % (pid, D, T, stage, non, noff, ncert, 2 * noff, bad, out, 24 + len(on_raw) + len(off_raw)))

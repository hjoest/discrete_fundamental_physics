#!/usr/bin/env python3
"""Optional compiled-C 4D lattice Monte Carlo benchmark driver for Companion Paper VII.

Generates the exact 648-element Sigma(216 x 3) Connes-projection tables
(A_F = C + H + M_3(C)) from src/nonperturbative_qft.py into a temporary build
directory, compiles src/mc_zm_sigma648.c with gcc -O3 -lm, and reproduces the
large-volume 6^4 (SU(3) vs. M_3(C) with Creutz ratios chi(2,2), chi(3,3) and
radial/U(1)_B mass gaps) and 4^4 (exact 648-integer discrete ring Z_10[Sigma(216 x 3)]
with live cross-block correlation tracking) benchmarks.

Usage:
    python3 run_paper7_4d_mc.py          # Full 6^4 + 4^4 benchmark (~2 min)
    python3 run_paper7_4d_mc.py --quick  # Fast 4^4 verification (~15 s)
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from src.nonperturbative_qft import (
    _build_sigma648_connes_projections,
    build_sigma648_su3_matrices,
)


def write_tables_header(out_path: Path) -> None:
    mats3 = build_sigma648_su3_matrices()
    m3_flat, rho_h, chi_c, _, _ = _build_sigma648_connes_projections(mats3)
    with out_path.open("w", encoding="utf-8") as f:
        f.write("#ifndef SIGMA648_TABLES_H\n#define SIGMA648_TABLES_H\n\n")
        f.write("#define SIGMA_N 648\n#define SIGMA_ID 0\n\n")
        f.write("static const double SIGMA_M3[648][18] = {\n")
        for row in m3_flat:
            f.write("  {" + ", ".join(f"{x:.15f}" for x in row) + "},\n")
        f.write("};\n\n")
        f.write("static const double SIGMA_H[648][4] = {\n")
        for q in rho_h:
            f.write(f"  {{{q[0]:.6f}, {q[1]:.6f}, {q[2]:.6f}, {q[3]:.6f}}},\n")
        f.write("};\n\n")
        f.write("static const double SIGMA_C[648][2] = {\n")
        for z in chi_c:
            f.write(f"  {{{z[0]:.15f}, {z[1]:.15f}}},\n")
        f.write("};\n\n#endif\n")


def run_case(exe: Path, args: list[str]) -> None:
    cmd = [str(exe)] + args
    subprocess.run(cmd, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run compiled-C 4D Z_M[Sigma(216 x 3)] lattice MC benchmarks.")
    parser.add_argument("--quick", action="store_true", help="Run fast 4^4 smoke benchmark (~15 s)")
    parser.add_argument("--cc", default="gcc", help="C compiler to invoke (default: gcc)")
    ns = parser.parse_args()

    if shutil.which(ns.cc) is None:
        print(f"Error: C compiler '{ns.cc}' not found on PATH.", file=sys.stderr)
        return 1

    repo_root = Path(__file__).resolve().parent
    c_src = repo_root / "src" / "mc_zm_sigma648.c"
    if not c_src.exists():
        print(f"Error: missing {c_src}", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="mc_zm_sigma648_") as tmpdir:
        tmp = Path(tmpdir)
        hdr = tmp / "sigma648_tables.h"
        exe = tmp / "mc_zm_sigma648"
        print("Generating exact 648-element Sigma(216 x 3) Connes tables...")
        write_tables_header(hdr)
        print(f"Compiling {c_src.name} with {ns.cc} -O3 -lm...")
        subprocess.run([ns.cc, "-O3", "-Wall", "-I", str(tmp), str(c_src), "-o", str(exe), "-lm"], check=True)

        if ns.quick:
            print("\n=== QUICK 4D BENCHMARK (4^4: SU(3) vs. M_3(C) vs. EXACT 648-INTEGER Z_10[Sigma]) ===")
            run_case(exe, ["su3", "4", "6.00", "0", "0", "2.0", "10", "hot", "150", "150", "101"])
            run_case(exe, ["su3", "4", "18.46", "0", "0", "2.0", "10", "hot", "150", "150", "102"])
            run_case(exe, ["m3c", "4", "6.00", "20", "0", "2.0", "10", "hot", "150", "150", "201"])
            run_case(exe, ["m3c", "4", "6.00", "20", "0", "2.0", "10", "cold", "150", "150", "202"])
            run_case(exe, ["m3c", "4", "6.00", "40", "40", "2.0", "10", "hot", "150", "150", "203"])
            run_case(exe, ["zm", "4", "6.00", "0", "0", "2.0", "10", "hot", "120", "80", "301"])
            run_case(exe, ["zm", "4", "18.46", "40", "40", "2.0", "10", "hot", "400", "200", "302"])
            run_case(exe, ["zm", "4", "18.46", "40", "40", "2.0", "10", "cold", "400", "200", "303"])
        else:
            print("\n=== EXP 1: CONTROL BENCHMARK — EXACT 4D CONTINUOUS SU(3) ON 6^4 ===")
            for beta, start, seed in [
                ("5.70", "hot", "101"), ("5.70", "cold", "102"),
                ("6.00", "hot", "103"), ("6.00", "cold", "104"),
                ("6.50", "hot", "105"),
                ("18.46", "hot", "106"), ("18.46", "cold", "107"),
            ]:
                run_case(exe, ["su3", "6", beta, "0", "0", "2.0", "10", start, "150", "200", seed])

            print("\n=== EXP 2: 4D CONNES BLOCK M_3(C) PINNING, U(1)_B TRANSITION & MASS GAPS ON 6^4 ===")
            for beta, lam, gam, start, seed in [
                ("6.00", "20", "0", "hot", "401"), ("6.00", "20", "0", "cold", "402"),
                ("5.70", "20", "20", "hot", "403"), ("5.70", "20", "20", "cold", "404"),
                ("6.00", "20", "20", "hot", "405"), ("6.00", "20", "20", "cold", "406"),
                ("6.50", "20", "20", "hot", "407"),
                ("18.46", "40", "40", "hot", "408"), ("18.46", "40", "40", "cold", "409"),
                ("6.00", "2", "20", "hot", "210"),
                ("6.00", "5", "20", "hot", "410"),
                ("6.00", "10", "20", "hot", "411"),
                ("6.00", "40", "40", "hot", "412"),
                ("6.00", "80", "80", "hot", "413"),
            ]:
                run_case(exe, ["m3c", "6", beta, lam, gam, "2.0", "10", start, "200", "200", seed])

            print("\n=== EXP 3 & 4: EXACT 648-INTEGER Z_10[Sigma(216 x 3)] ON 4^4 (sigma=2.0, M=10) ===")
            for mode, beta, lam, gam, start, th, ms, seed in [
                ("zm", "6.00", "0", "0", "hot", "200", "200", "301"),
                ("zm", "5.70", "20", "20", "hot", "500", "300", "501"),
                ("zm", "5.70", "20", "20", "cold", "500", "300", "502"),
                ("zm", "6.00", "20", "20", "hot", "500", "300", "503"),
                ("zm", "6.00", "20", "20", "cold", "500", "300", "504"),
                ("zm", "18.46", "40", "40", "hot", "600", "300", "505"),
                ("zm", "18.46", "40", "40", "cold", "600", "300", "506"),
                ("su3", "5.70", "0", "0", "hot", "200", "300", "309"),
                ("su3", "6.00", "0", "0", "hot", "200", "300", "310"),
                ("su3", "18.46", "0", "0", "hot", "200", "300", "311"),
            ]:
                run_case(exe, [mode, "4", beta, lam, gam, "2.0", "10", start, th, ms, seed])

    print("\n4D Z_M[Sigma(216 x 3)] C MONTE CARLO BENCHMARK COMPLETED.")
    return 0


if __name__ == "__main__":
    os.environ.setdefault("PYTHONUNBUFFERED", "1")
    sys.exit(main())

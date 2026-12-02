"""Cut a HITEMP/HITRAN line list (160-character .par, plain or .bz2) down to
the lines a flue-gas table needs: a wavenumber window, and an intensity
above a threshold at some temperature up to t_max.

    python3 tools/data/extract_hitemp.py OUT IN [IN ...] --nu 225 6025 --smin 1e-25 --tmax 2000

IN may be plain .par, .par.bz2 or .zip (the H2O list of HITEMP 2010 comes
in wavenumber pieces: give all of them).

The test leaves out the partition sum, so it keeps a few lines too many,
never too few: S(T) <= S296 exp(c2 E'' (1/296 - 1/T)).
"""
import argparse
import bz2
import io
import math
import zipfile

C2 = 1.4387769  # cm K


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dst")
    p.add_argument("src", nargs="+")
    p.add_argument("--nu", nargs=2, type=float, default=[225.0, 6025.0])
    p.add_argument("--smin", type=float, default=1e-27)
    p.add_argument("--tmax", type=float, default=2000.0)
    a = p.parse_args()
    lo, hi = a.nu
    f = C2 * (1.0 / 296.0 - 1.0 / a.tmax)
    log_smin = math.log(a.smin)
    seen = kept = 0
    with open(a.dst, "w") as fout:
        for src in a.src:
            for fin in records(src):
                for rec in fin:
                    seen += 1
                    try:
                        nu = float(rec[3:15])
                        if nu < lo or nu > hi:
                            continue
                        s = float(rec[15:25])
                        e = float(rec[45:55])
                    except ValueError:
                        continue
                    if s > 0.0 and math.log(s) + f * max(e, 0.0) >= log_smin:
                        fout.write(rec if rec.endswith("\n") else rec + "\n")
                        kept += 1
                    if seen % 10_000_000 == 0:
                        print(f"{seen:,} lines read, {kept:,} kept", flush=True)
            print(f"{src}: done, {seen:,} lines read so far, {kept:,} kept", flush=True)
    print(f"{seen:,} lines read, {kept:,} kept in {a.dst}")


def records(src):
    """Text streams of the line records of one input file."""
    if src.endswith(".zip"):
        with zipfile.ZipFile(src) as z:
            for name in z.namelist():
                if not name.endswith("/"):
                    with z.open(name) as raw:
                        yield io.TextIOWrapper(raw, encoding="ascii", errors="replace")
    elif src.endswith(".bz2"):
        with bz2.open(src, "rt", encoding="ascii", errors="replace") as f:
            yield f
    else:
        with open(src, encoding="ascii", errors="replace") as f:
            yield f

if __name__ == "__main__":
    main()

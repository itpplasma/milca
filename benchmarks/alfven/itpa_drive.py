"""ITPA-EP TAE (Koenies et al. 2018): full ideal-MHD mode and fast-ion drive with MILCA.

Usage: MILCA_BUILD=<build> itpa_drive.py WORK_DIR [T_keV ...]   (default 400; WORK_DIR from make_boozer.py)
Writes the decks and outputs of ideal_alfven_vmec and tae_drive to WORK_DIR/drive/
and prints the full-MHD frequency and, per temperature, gamma [1/s] of
  zow       zero orbit width, reduced mode
  zow_mhd   zero orbit width, full-MHD mode
  fow_mhd   finite orbit width, F0 at the guiding-centre position, full-MHD mode
  flr_mhd   fow_mhd with the gyro-ring average on 16 points
"""
import os
import subprocess
import sys
from pathlib import Path

work = Path(sys.argv[1]).resolve()
temperatures = [float(t) for t in sys.argv[2:]] or [400.0]
build = Path(os.environ["MILCA_BUILD"])
out = work / "drive"
out.mkdir(exist_ok=True)
bc, wout = work / "ITPA_Konies2018.bc", work / "wout_ITPA_Konies2018.nc"
rho = 2e19 * 1.00727647 * 1.66053906660e-27
table = out / "full_mhd_tae.tab"


def run(app, name, text):
    deck = out / f"{name}.in"
    deck.write_text(text)
    result = subprocess.run([str(build / app), str(deck)], check=True, capture_output=True, text=True).stdout
    (out / f"{name}.out").write_text(result)
    return result


run("ideal_alfven_vmec", "full_mhd", f"""{wout}
10.0 {rho!r} 1.6666666666666667
120 3
-6 5 16
64 1
63.5 24
0
{bc}
63.86 0.0025 0.9975 400 5 16 6
{table}
""")
print("full MHD TAE", table.read_text().split("\n")[0])

harmonics = "12\n" + "".join(f"{m} 6\n" for m in range(5, 17))
for t in temperatures:
    head = (f"{bc}\n{rho!r} 64 1\n100 3 0.0025 0.9975\n{harmonics}-65.7\n"
            f"2.013553 1 {t:g} 1.44131e17 0.49123 0.298228 0.198739 0.521298 0\n48 0.02 0.98 16\n")
    mode = f"table {table}\n"
    decks = {"zow": "-5 25 8 1e-4\n", "zow_mhd": "-5 25 8 1e-4\n" + mode,
             "fow_mhd": "-10 30 8 1e-4\n48 96 0 0 16 2\n" + mode,
             "flr_mhd": "-10 30 8 1e-4\n48 96 0 2 16 2\n" + mode}
    for name, tail in decks.items():
        result = run("tae_drive", f"{name}_T{t:g}", head + tail)
        gamma = next(line.split()[3] for line in result.splitlines() if line.startswith("P_W"))
        print(f"T_f {t:g} keV {name} {float(gamma):.4e}", flush=True)

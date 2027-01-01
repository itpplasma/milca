"""Confinement times of stellarators against ISS95 as a table for cases/stellarators.nml.

Usage: stellarators.py points.csv OUTPUT.csv. points.csv: markers read from the vector graphics of
10.13182/fst07-a1281 (figures 1, 2) and 10.1088/1741-4326/abbc4a (figure 3), reading error 0.5 % and 3.5 %.
The second paper draws ISS95 with the prefactor of W7-AS, 0.105 instead of 0.079. W7-AS is taken from the first.
"""
import csv
import sys

CLASS = {"ATF": "heliotron", "CHS": "heliotron", "HeliotronE": "heliotron", "LHD": "heliotron", "HeliotronJ": "helical axis",
         "TJ-II": "helical axis", "HSX": "helical axis", "W7-A": "low shear", "W7-AS": "low shear", "W7-X": "low shear"}
names = {name.lower().replace("-", "").replace(" ", "").replace("_", ""): name for name in CLASS}
with open(sys.argv[1], newline="") as file, open(sys.argv[2], "w", newline="") as out:
    table = csv.writer(out)
    table.writerow(["DEVICE", "CLASS", "TAU", "ISS95"])
    for row in csv.DictReader(file):
        device = names.get(row["device"].lower().replace("-", "").replace(" ", "").replace("_", ""))
        late = row["source"] == "stroth2021"
        values = [v for k, v in row.items() if k not in ("source", "device")]
        if device is None or (late and device == "W7-AS") or not values[0] or not values[1]:
            continue
        table.writerow([device, CLASS[device], f"{10 ** float(values[0]):.6g}",
                        f"{10 ** float(values[1]) * (0.079 / 0.105 if late else 1):.6g}"])

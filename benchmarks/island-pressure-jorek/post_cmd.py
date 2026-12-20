"""usage: post_cmd.py [LAST PREV]. Print the jorek2_postproc commands of the coupled case: p, rho, Psi and u
along the four rays theta = 0, pi/2, pi, 3 pi/2 at phi = 0 for the last two
outputs (stationarity), and along 32 rays at 9 planes for the last output
(the resonant field c21 of compare.py)."""
import math
import sys

LAST, PREV = (int(a) for a in sys.argv[1:3]) if len(sys.argv) > 2 else (60, 50)


def ray(theta, phi):
    return (f"  pol_line 3.0 0.0 {3 + 0.99 * math.cos(theta):.6f} "
            f"{0.99 * math.sin(theta):.6f} {phi:.6f}")


print("namelist input\njorek-units\nset linepoints 100\n"
      "expressions R Z phi T rho Psi u\nmark_coords 1")
print(f"for step {PREV} to {LAST} by {LAST - PREV} do")
for k in range(4):
    print(ray(k * math.pi / 2, 0.0))
print("done")
print(f"for step {LAST} do")
for j in range(9):
    for k in range(32):
        print(ray(2 * math.pi * k / 32, 2 * math.pi * j / 9))
print("done")

# Synthetic rates of hydrogen in the directory $dir, for the tests that source this file.
mkdir -p $dir
# log10 of rates in cm3/s and W cm3 in the layout of ADF11 for the temperatures 1 to 10^4 eV.
rate() {
  awk -v kind="$1" -v named="$2" 'BEGIN {
    print "    1    4    9    1    1     /SYNTHETIC/       /GCR PROJECT/"
    line = sprintf("%80s", ""); gsub(/ /, "-", line); print line
    printf "%10.5f%10.5f%10.5f%10.5f\n", 10, 12, 14, 16
    for (i = 0; i < 9; i++) printf "%10.5f%s", i/2, (i%8 == 7 || i == 8) ? "\n" : ""
    print "------------/ IPRT= 1  / IGRD= 1  /--------/ Z1= 1   / DATE= 01/01/26"
    for (i = 0; i < 9; i++) {
      t = 10^(i/2); l = log(10)
      if (kind == "scd") y = log(3e-8*exp(-13.6/t)*(t/(t + 10)))/l
      if (kind == "acd") y = log(3e-13/sqrt(t))/l
      if (kind == "plt") y = log(3e-26*exp(-10.2/t))/l
      if (kind == "prb") y = log(1e-32*sqrt(t))/l
      if (kind == "ccd") y = log(1e-8*t^0.3)/l
      printf "%12.6f%12.6f%12.6f%12.6f\n", y, y, y, y
    }
    print "C" substr(line, 2)
  }' > $dir/$1.dat
}
for kind in scd acd plt prb ccd; do rate $kind; done
# Shares of particles and energy that the wall reflects, R = 1 - (1 - R0) cos(angle).
reflect() {
  printf '# quantity: particle_reflection\n# process: %s\n# source: synthetic\n# x: eV\n# y: 1\n' $1 | \
    sed "s/particle_reflection/$1_reflection/"
  printf '# second: deg\n# second_values: 0 30 60 85\n'
  awk -v r="$2" 'BEGIN {c[1] = 1; c[2] = 0.866; c[3] = 0.5; c[4] = 0.087
    for (e = 1; e <= 10000; e *= 10) {
      printf "%g", e; for (k = 1; k <= 4; k++) printf " %.5f", (r < 1 ? 1 - (1 - r/e^0.1)*c[k] : 1)
      print ""}}'
}
reflect particle 1 > $dir/all.dat; reflect energy 1 > $dir/all-energy.dat
reflect particle 0.5 > $dir/share.dat; reflect energy 0.3 > $dir/energy.dat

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

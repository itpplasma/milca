// Comparison of a browser build with the native program. Each ran the same case again with
// all inputs changed in the last places. The rounding error of a number is the largest change
// that this causes, and the two results may differ by the sum of both errors.
export const ULP = 2 ** -52;

let seed = 1;
const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
/** A change of up to 8 units in the last place, relative to the value. */
export const lastPlaces = () => Math.round(16 * random() - 8) * ULP;

function rounding(runs, stride, window) {
  const error = Array.from(runs[0], (v, i) => Math.max(...runs.map((r) => Math.abs(r[i] - v))));
  if (!stride) return error;
  return error.map((_, i) => {
    let e = 0;
    for (let k = i - window * stride; k <= i + window * stride; k += stride) e = Math.max(e, error[k] ?? 0);
    return e;
  });
}

/**
 * Compares a[0] with b[0], lists of numbers of the native and the browser runs, prints one row
 * of the table and returns how many numbers are outside of their limits. stride: numbers per
 * record of a history, whose error is the largest within 10 records, because one record is a
 * single sample of it.
 */
export function compare(name, part, a, b, stride = 0) {
  if ([...a, ...b].some((r) => r.length !== a[0].length)) {
    console.log(`${name}, ${part}: native ${a[0].length} and browser ${b[0].length} numbers`);
    return 1;
  }
  const [ea, eb] = [a, b].map((runs) => rounding(runs, stride, 10));
  let difference = 0, ratio = 0, failed = 0;
  a[0].forEach((v, i) => {
    const w = b[0][i], d = Math.abs(v - w), limit = ea[i] + eb[i] + 8 * ULP * Math.abs(v);
    if (!(d <= limit)) failed++;
    if (d > 0) {
      // Without a significant digit, such as the heating of an ignited plasma, there is no relative one.
      if (Math.abs(v) > limit) difference = Math.max(difference, d / Math.abs(v));
      ratio = Math.max(ratio, d / limit);
    }
  });
  console.log(`| ${name} | ${part} | ${a[0].length} | ${difference.toExponential(1)} | ${ratio.toFixed(2)} |`);
  return failed;
}
export const heading = "| case | part | numbers | largest relative difference | largest difference / limit |\n|---|---|---|---|---|";

export function finish(failed) {
  console.log(failed ? `FAIL: ${failed} numbers outside of their limits` : "PASS");
  process.exit(failed ? 1 : 0);
}

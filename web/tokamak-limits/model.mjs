// Calls of the WebAssembly build of milca_tokamak_discharge (docs/tokamak-limits-course.md).
export const MAXREC = 6000;

export async function loadModel(factory) {
  const mod = await factory();
  const ints = mod._malloc(7 * 4);
  mod._milca_td_sizes(ints, ints + 4, ints + 8, ints + 12, ints + 16, ints + 20);
  const [nx, npar, nout, nser, nprof, nramp] = mod.HEAP32.slice(ints / 4, ints / 4 + 6);
  const f64 = (n) => mod._malloc(8 * n);
  const par = f64(npar), ramp = f64(nramp), out = f64(nout), prof = f64(nx * nprof);
  const ser = f64(nser * MAXREC), pro = f64(nx * nprof * MAXREC);
  const put = (at, n, values) => {
    mod.HEAPF64.fill(0, at / 8, at / 8 + n);
    mod.HEAPF64.set(values, at / 8);
  };
  const get = (at, n) => mod.HEAPF64.slice(at / 8, at / 8 + n);
  return {
    nx, npar, nout, nser, nprof, nramp,
    limits(p) {
      put(par, npar, p);
      mod._milca_td_limits(par, out, prof, ints + 24);
      return {status: mod.HEAP32[ints / 4 + 6], out: get(out, nout), prof: get(prof, nx * nprof)};
    },
    run(p, r) {
      put(par, npar, p);
      put(ramp, nramp, r);
      mod._milca_td_run(par, ramp, MAXREC, ints, ser, pro, ints + 24);
      const nrec = mod.HEAP32[ints / 4];
      return {status: mod.HEAP32[ints / 4 + 6], nrec, series: get(ser, nser * nrec), profiles: get(pro, nx * nprof * nrec)};
    },
  };
}

// The orbits of boozer_mc.f90 and boozer_mc_path.f90 on one GPU: the same field (the tables of
// boozer_mc_path.f90), the same generated equations (milca_*_leaves.cuh), steps, random numbers and sums.
// This file holds interpolation, steps, sums and the order of the work alone. Place, time and collisions are
// always double. Rates and field are in R, float or double: a rate in float is added to a place in double.
// Every thread follows one marker and takes the next one when its marker has ended or needs the host: the
// flights of atoms and the ways outside of the plasma are those of the CPU.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <new>
#include <vector>
#include "milca_boozer_orbit_leaves.cuh"
#include "milca_boozer_midpoint_leaves.cuh"
#include "milca_edge_impurity_leaves.cuh"
#include "milca_neutral_beam_leaves.cuh"
#define TRY(call) do { int e_ = (int)(call); if (e_) { fprintf(stderr, "boozer_mc_gpu.cu:%d error %d\n", __LINE__, e_); \
    return e_; } } while (0)
#define DEV __device__ __forceinline__
#define UNROLL _Pragma("unroll")

namespace {
const int P = 6;                  // B-splines in a cell, degree 5
// 120 times a B-spline of degree 5 on equal cells has whole numbers as coefficients, which float holds
// exactly. Rounded ones leave jumps of |B| between the cells and double the energy error of float rates.
const double SCALE = 120;
enum { END_TIME = 1, END_THERMAL = 2, END_LOST = 3, CAUGHT = -1, AT_EDGE = -2 }; // below 0: on to the host

template<class R> struct field {
    int cells, n1, n12, start2, start3, nt, nz; // start: first coefficient of the window in cell 0
    double per[3], axis, per_nt, per_nz; R psi_s;
    R *coef, *radial, *profile, *chi; double *low, *per_width; int *first;
    R angular[P*P], a[7][7], e[7];  // a[i][j]: weight of rate j in stage i
};
template<class R> struct point {
    R co, si, r, b, b_r, b_t, b_z, q, q_r, q_t, q_z, h[12], iota, g, i, iota_s, g_s, i_s, g_ss, i_ss, chi;
};                                // h: b_rr b_rt b_rz b_tt b_tz b_zz q_rt q_rz q_tt q_tz q_zz q_rr, chi: integral of iota over s

// The generated equations in either precision
#define FIRST(R) const field<R>& f, const point<R>& x, R u, R w, R km
#define PASS x.co, x.si, x.r, u, w, km, x.b, x.b_r, x.b_t, x.b_z, x.q, x.q_t, x.q_z, x.iota, x.g, x.i, x.g_s, x.i_s, f.psi_s
#define SECOND x.h[0], x.h[1], x.h[2], x.h[3], x.h[4], x.h[5], x.q_r, x.h[6], x.h[7], x.h[8], x.h[9], x.h[10], x.iota_s, x.g_ss, x.i_ss
DEV void rates(FIRST(float), float* k) { boozer_rates_f32(PASS, k, k + 1, k + 2, k + 3); }
DEV void rates(FIRST(double), double* k) { boozer_rates_f64(PASS, k, k + 1, k + 2, k + 3); }
DEV void tangent(FIRST(float), const float* d, float* k) { boozer_rates_tangent_f32(PASS, SECOND, d[0], d[1], d[2], d[3], d[4], d[5],
    k, k + 1, k + 2, k + 3); }
DEV void tangent(FIRST(double), const double* d, double* k) { boozer_rates_tangent_f64(PASS, SECOND, d[0], d[1], d[2], d[3], d[4],
    d[5], k, k + 1, k + 2, k + 3); }
DEV void adjoint(FIRST(float), const float* l, float* g) { boozer_rates_adjoint_f32(PASS, SECOND, l[0], l[1], l[2], l[3],
    g, g + 1, g + 2, g + 3, g + 4, g + 5); }
DEV void adjoint(FIRST(double), const double* l, double* g) { boozer_rates_adjoint_f64(PASS, SECOND, l[0], l[1], l[2], l[3],
    g, g + 1, g + 2, g + 3, g + 4, g + 5); }
DEV float angle(double y, double x, float) { return atan2f((float)y, (float)x); }
DEV double angle(double y, double x, double) { return atan2(y, x); }

// Values v of the B-splines at t in a cell, and their derivatives in t
template<class R, int ORDER> DEV void basis(const R* c, R t, R* v, R* d, R* s)
{
    UNROLL for (int j = 0; j < P; j++) {
        R a = c[j*P + P - 1], b = 0, e = 0;
        UNROLL for (int k = P - 2; k >= 0; k--) { if (ORDER > 1) e = e*t + b; b = b*t + a; a = a*t + c[j*P + k]; }
        v[j] = a; d[j] = b; if (ORDER > 1) s[j] = 2*e;
    }
}
DEV int cell_of(double x, double per, int n, double per_n, double* t)
{
    double u = x*per, c = floor(u); *t = u - c; int k = (int)(c - n*floor(c*per_n)); return k < 0 ? k + n : k < n ? k : k - n;
}
template<class R> struct pair_of;
template<> struct pair_of<float> { typedef float2 type; };
template<> struct pair_of<double> { typedef double2 type; };
// Field at y. Sums run over the differences of the coefficients to one of them: the derivatives are
// then as exact as the variation in a cell allows, not as exact as the field itself.
template<class R, int ORDER> DEV void evaluate(const field<R>& f, const double* y, point<R>& x)
{
    typedef typename pair_of<R>::type both;
    double s = y[0]*y[0] + y[1]*y[1], t; R root = sqrt((R)s);
    double rho = root > 0 ? (double)root + (double)((R)(s - (double)root*(double)root)/(2*root)) : 0.0;
    R inverse = root > 0 ? 1/root : (R)0; x.co = root > 0 ? (R)y[0]*inverse : (R)1; x.si = (R)y[1]*inverse;
    if (rho < f.axis) { rho = f.axis; s = rho*rho; }
    x.r = (R)rho;
    double v = rho*f.per[0] + 0.5; int c = (int)v; if (c > f.cells - 1) c = f.cells - 1;
    R b1[P], d1[P], s1[P], b2[P], d2[P], s2[P], b3[P], d3[P], s3[P];
    basis<R, ORDER>(f.radial + c*P*P, (R)(v - c), b1, d1, s1);
    int c2 = cell_of(angle(y[1], y[0], (R)0), f.per[1], f.nt, f.per_nt, &t); basis<R, ORDER>(f.angular, (R)t, b2, d2, s2);
    int c3 = cell_of(y[2], f.per[2], f.nz, f.per_nz, &t); basis<R, ORDER>(f.angular, (R)t, b3, d3, s3);
    const R* base = f.coef + 2*(size_t)(f.first[c] + f.n1*(c2 + f.start2) + (size_t)f.n12*(c3 + f.start3));
    const R* mid = base + 2*(2 + 2*f.n1 + (size_t)2*f.n12); R o[2] = {mid[0], mid[1]};
    R z[2][10] = {};              // 1 r t z rr rt rz tt tz zz
    UNROLL for (int k = 0; k < P; k++) {
        R a[2][6] = {};           // 1 r t rr rt tt
        UNROLL for (int j = 0; j < P; j++) {
            const both* l = (const both*)base + j*f.n1 + (size_t)k*f.n12;
            both c[P];            // both quantities in one load
            UNROLL for (int i = 0; i < P; i++) c[i] = l[i];
            UNROLL for (int m = 0; m < 2; m++) {
                R p0 = 0, p1 = 0, p2 = 0;
                UNROLL for (int i = 0; i < P; i++) { R e = (m ? c[i].y : c[i].x) - o[m]; p0 += b1[i]*e;
                    if (m == 0 || ORDER > 1) p1 += d1[i]*e; if (ORDER > 1) p2 += s1[i]*e; }
                a[m][0] += b2[j]*p0; a[m][1] += b2[j]*p1; a[m][2] += d2[j]*p0;
                if (ORDER > 1) { a[m][3] += b2[j]*p2; a[m][4] += d2[j]*p1; a[m][5] += s2[j]*p0; }
            }
        }
        UNROLL for (int m = 0; m < 2; m++) {
            z[m][0] += b3[k]*a[m][0]; z[m][1] += b3[k]*a[m][1]; z[m][2] += b3[k]*a[m][2]; z[m][3] += d3[k]*a[m][0];
            if (ORDER > 1) { z[m][4] += b3[k]*a[m][3]; z[m][5] += b3[k]*a[m][4]; z[m][6] += d3[k]*a[m][1];
                z[m][7] += b3[k]*a[m][5]; z[m][8] += d3[k]*a[m][2]; z[m][9] += s3[k]*a[m][0]; }
        }
    }
    UNROLL for (int m = 0; m < 2; m++) UNROLL for (int i = 0; i < (ORDER > 1 ? 10 : 4); i++) z[m][i] *= (R)(1/(SCALE*SCALE*SCALE));
    R hr = (R)f.per[0], ht = (R)f.per[1], hz = (R)f.per[2];
    x.b = z[0][0] + o[0]; x.b_r = hr*z[0][1]; x.b_t = ht*z[0][2]; x.b_z = hz*z[0][3];
    x.q = z[1][0] + o[1]; x.q_r = hr*z[1][1]; x.q_t = ht*z[1][2]; x.q_z = hz*z[1][3];
    if (ORDER > 1) {
        x.h[0] = hr*hr*z[0][4]; x.h[1] = hr*ht*z[0][5]; x.h[2] = hr*hz*z[0][6]; x.h[3] = ht*ht*z[0][7]; x.h[4] = ht*hz*z[0][8];
        x.h[5] = hz*hz*z[0][9]; x.h[6] = hr*ht*z[1][5]; x.h[7] = hr*hz*z[1][6]; x.h[8] = ht*ht*z[1][7]; x.h[9] = ht*hz*z[1][8];
        x.h[10] = hz*hz*z[1][9]; x.h[11] = hr*hr*z[1][4];
    }
    const R* p = f.profile + 12*c; R n = (R)f.per_width[c], q = (R)((s - f.low[c])*f.per_width[c]), val[3], der[3], two[3];
    UNROLL for (int m = 0; m < 3; m++, p += 4) { val[m] = p[0] + q*(p[1] + q*(p[2] + q*p[3]));
        der[m] = n*(p[1] + q*(2*p[2] + 3*q*p[3])); two[m] = n*n*(2*p[2] + 6*q*p[3]); }
    x.iota = val[0]; x.g = val[1]; x.i = val[2]; x.iota_s = der[0]; x.g_s = der[1]; x.i_s = der[2]; x.g_ss = two[1]; x.i_ss = two[2];
    p -= 12; if (ORDER > 1) x.chi = f.chi[c] + q/n*(p[0] + q*(p[1]/2 + q*(p[2]/3 + q*p[3]/4)));
}
// Place of stage i: the sum of the rates in R, the addition to the place in double
template<class R, int N> DEV void stage(const field<R>& f, int i, double h, const double* y, const R k[][N], double* z)
{
    R hr = (R)h;
    UNROLL for (int m = 0; m < 4; m++) { R s = 0; UNROLL for (int j = 0; j < i; j++) s += f.a[i][j]*k[j][m]; z[m] = y[m] + (double)(hr*s); }
}

// ---- random numbers ----
// Words of fortnum_rng: Threefry-2x64 with 20 rounds of Salmon et al., SC'11. Word i of a marker is the
// half i mod 2 of the block i/2, so that the number of words drawn is the whole state.
struct pair { uint64_t a, b; };
DEV pair block(uint64_t k0, uint64_t k1, uint64_t counter)
{
    const int turn[8] = {16, 42, 12, 31, 16, 32, 24, 21}; const uint64_t key[3] = {k0, k1, 0x1BD11BDAA9FC1A22ull ^ k0 ^ k1};
    pair x = {counter + k0, k1};
    UNROLL for (int i = 0; i < 20; i++) {
        x.a += x.b; x.b = x.b << turn[i & 7] | x.b >> (64 - turn[i & 7]); x.b ^= x.a;
        if ((i & 3) == 3) { int j = i/4 + 1; x.a += key[j % 3]; x.b += key[(j + 1) % 3] + j; }
    }
    return x;
}
DEV double unit(uint64_t x) { return (double)(x >> 11)*0x1p-53; }
// Two normal numbers from the next two words
DEV void normals(uint64_t k0, uint64_t k1, long long* words, double* n)
{
    pair x = block(k0, k1, *words >> 1);
    if (*words & 1) { x.a = x.b; x.b = block(k0, k1, (*words >> 1) + 1).a; }
    *words += 2;
    double r = sqrt(-2*log(fmax(unit(x.a), 0x1p-53))), angle = 2*M_PI*unit(x.b); n[0] = r*cos(angle); n[1] = r*sin(angle);
}

DEV double uniform(uint64_t k0, uint64_t k1, long long* words)
{
    pair x = block(k0, k1, *words >> 1); return unit((*words)++ & 1 ? x.b : x.a);
}

// ---- collisions, collide_rates and collide_step of boozer_mc_collide.f90 ----
const int SPECIES = 11;           // electrons and ions
const double EPSILON0 = 8.8541878128e-12, HBAR = 1.054571817e-34; // of test_collisions.f90
struct plasma {                   // profile: density and temperatures at the edges of equal cells of r
    int on, cells, species, steps; double *profile, mass[SPECIES], charge[SPECIES], share[SPECIES];
    double logarithm, debye, m, q, thermal, collision_share, coldest, slowest; uint64_t k0, k1;
};
DEV double collide(const plasma& p, int part, double density, double temperature, double h, const double* n, double& speed, double& along)
{
    double k = sqrt(p.debye*density/temperature), drag = 0, par = 0, perp = 0;
    for (int i = part ? 1 : 0; i < (part ? p.species : 1); i++) {
        double vt = sqrt(2*temperature/p.mass[i]), x = fmax(speed/vt, 1e-8), log_ = p.logarithm, slope = 0, other, d_other, gam, a[3], d[3];
        if (!(log_ > 0)) {
            impurity_coulomb_logarithm_f64(p.q, p.charge[i], p.m, p.mass[i], speed, vt, k, EPSILON0, HBAR, &log_, &slope, &other, &d_other);
            if (other < log_) { log_ = other; slope = d_other; }
            if (log_ < 1) { log_ = 1; slope = 0; }
        }
        impurity_landau_rate_f64(p.q, p.charge[i], log_, p.share[i]*density, EPSILON0, p.m, &gam);
        if (x < 0.5) impurity_landau_coefficients_series_f64(x, p.m/p.mass[i], a, a + 1, a + 2);
        else impurity_landau_coefficients_f64(x, p.m/p.mass[i], a, a + 1, a + 2);
        impurity_landau_variances_f64(gam, a[0], a[1], a[2], vt, d, d + 1, d + 2);
        drag += d[0] + d[1]/2*slope/log_; par += d[1]; perp += d[2];
    }
    double nu = fabs(drag)/fmax(speed, sqrt(temperature/p.m)) + (par + 2*perp)/fmax(speed*speed, 3*temperature/p.m);
    double across = sqrt(fmax(speed*speed - along*along, 0.0)), v;
    if (perp*h < 0.1*speed*speed) orbit_turn_f64(speed, along, across, drag, par, perp, h, n[0], n[1], n[2], &v, &along);
    else orbit_kick_f64(speed, along, across, drag, par, perp, h, n[0], n[1], n[2], &v, &along);
    speed = fmax(fabs(v), p.slowest);
    return nu;
}

// Collisions of a step in one group of steps, draw of boozer_mc.f90: chance up to the collision and the
// end of the group, longest time of a collision, and the one for the next group
struct schedule { double due, left, allowed, pause; };
DEV double draw(schedule& g, double span, int steps, uint64_t k0, uint64_t k1, long long* words)
{
    double p = g.allowed > 0 ? fmin(fmax(1.0/steps, span/g.allowed), 1.0) : 1.0, rest; int n = 0;
    if (p > 1 - 1e-9) p = 1;      // rounding must not shift the random numbers
    rest = p;
    while (rest > 0) {
        double part = fmin(rest, g.left);
        if (g.due > 0) { g.due = fmax(g.due - part, 0.0); n += g.due <= 0; }
        rest -= part; g.left -= part; if (g.left > 0) break;
        g.left = 1; g.due = 1 - uniform(k0, k1, words); g.allowed = g.pause;
    }
    return n*span/p;
}

// ---- sums over the markers, boozer_mc_tally_t ----
enum { Q_NUMBER, Q_PARALLEL, Q_PERPENDICULAR, Q_CURRENT, Q_ELECTRONS, Q_IONS, Q_THERMAL, Q_JOINED, Q_REACTION }; // TALLY_ - 1
enum { L_PROMPT, L_ORBIT };
const int CHANNELS = 8;           // room for the reactions
struct tally {
    int on, n, shells, ages, batches, rates; double *age, *rate, *shell, *lost, *alive, lowest, spacing, charge;
    DEV int shell_of(double r) const { int i = (int)(r*shells); return i < shells ? i : shells - 1; }
    DEV int bin(double t) const { int c = 0; for (int i = 0; i <= ages; i++) c += age[i] < t; return c < 1 ? 0 : c > ages ? ages - 1 : c - 1; }
    DEV double* at(int q, int i, int j, int group) const { return shell + q + n*(i + (size_t)shells*(j + (size_t)ages*group)); }
    DEV void gain(double* to, double number, double energy) const { atomicAdd(to, number); atomicAdd(to + 1, energy); }
};
template<class R> DEV void tally_step(const tally& s, int group, double weight, double m, double km, double w, double speed,
    const double* from, const double* y, double before, double t)
{
    R q[2][4 + CHANNELS]; int shell[2], rates = s.rates > 0 ? s.n - Q_REACTION : 0;
    UNROLL for (int i = 0; i < 2; i++) {
        const double* x = i ? y : from; shell[i] = s.shell_of(sqrt(x[0]*x[0] + x[1]*x[1]));
        R v = (R)speed, u = (R)x[3], w_ = (R)w, field = (R)km*v*v/(w_ + sqrt(w_*w_ + u*v*(u*v))), along = u*field/(R)km;
        q[i][0] = 1; q[i][1] = (R)m*along*along; q[i][2] = (R)m*(v*v - along*along)/2; q[i][3] = (R)s.charge*along*field;
        if (rates) {
            double e = (log(m*speed*speed/2) - s.lowest)/s.spacing; int c = e < 0 ? 0 : (int)e; if (c > s.rates - 2) c = s.rates - 2;
            e -= c;
            for (int j = 0; j < rates; j++) { const double* f = s.rate + c + (size_t)s.rates*(j + (size_t)rates*shell[i]);
                q[i][4 + j] = e < 0 ? (R)0 : (R)((1 - e)*f[0] + e*f[1]); }
        }
    }
    int j = 0; while (j + 1 < s.ages && s.age[j + 1] <= before) j++;
    for (;; j++) {
        double part = fmin(t, s.age[j + 1]) - fmax(before, s.age[j]);
        if (part > 0) {
            double c = weight*part/2;
            for (int a = 0; a < 4 + rates; a++) { int to = a < 4 ? a : a - 4 + Q_REACTION;
                if (shell[0] == shell[1]) atomicAdd(s.at(to, shell[0], j, group), c*((double)q[0][a] + (double)q[1][a]));
                else { atomicAdd(s.at(to, shell[0], j, group), c*(double)q[0][a]); atomicAdd(s.at(to, shell[1], j, group), c*(double)q[1][a]); } }
        }
        if (s.age[j + 1] >= t || j + 1 == s.ages) break;
        s.gain(s.alive + 2*(j + 1 + (size_t)(s.ages + 1)*group), weight, weight*m*speed*speed/2);
    }
}
DEV void tally_end(const tally& s, int kind, int group, double x, double e, bool prompt, const double* y, double t)
{
    int j = s.bin(t);
    if (kind == END_THERMAL) { int i = s.shell_of(sqrt(y[0]*y[0] + y[1]*y[1]));
        atomicAdd(s.at(Q_THERMAL, i, j, group), e); atomicAdd(s.at(Q_JOINED, i, j, group), x); }
    else if (kind == END_TIME) s.gain(s.alive + 2*(s.ages + (size_t)(s.ages + 1)*group), x, e);
    else s.gain(s.lost + 2*((prompt ? L_PROMPT : L_ORBIT) + 3*(j + (size_t)s.ages*group)), x, e);
}

// ---- markers until they end ----
struct marker {                   // marker_t of boozer_mc_gpu.f90
    double y[4], mu, speed, t, h, swept, depth; schedule due; // mu: magnetic moment over Z e, h: next step
    double span, inner, outer, b, weight, previous; // the last step: time and radii at its start and end
    long long words; int turns, state, kind, steps, index, prompt;
};
struct control { double km, t_max, tolerance, edge, weakest, longest; int markers, lanes, attempts, outside; };
struct gas { int n; double *atoms, energy; }; // density at equal steps of r, energy [keV/u] over speed^2
enum { FRESH = 1, FIRST_STEP = 2, AFTER_REJECT = 4, BACK = 8 }; // BACK: in the plasma again, before the collisions of the last step

// Rate [1/s] of the charge exchange, rate of boozer_mc_exchange_t
DEV double exchange_rate(const gas& g, double r, double speed)
{
    double x = fmin(r, 1.0)*(g.n - 1), sigma; int k = (int)x; if (k > g.n - 2) k = g.n - 2; x -= k;
    beam_exchange_f64(g.energy*speed*speed, &sigma);
    return pow(g.atoms[k], 1 - x)*pow(g.atoms[k + 1], x)*sigma*1e-20*speed;
}

// FULL: with collisions, sums, atoms and ways outside, which the plain orbits do without
template<class R, bool FULL> __global__ void follow(field<R> f, control c, plasma p, gas g, tally sum, marker* all, int* lane, int* next,
    int* active)
{
    int id = blockIdx.x*blockDim.x + threadIdx.x; if (id >= c.lanes) return;
    int m = lane[id]; if (m < 0) return;
    double y[4], z[4]; R k[7][4], km = (R)c.km; point<R> x; marker s;
    auto load = [&]() { s = all[m]; UNROLL for (int j = 0; j < 4; j++) y[j] = s.y[j]; s.state |= FRESH; };
    auto store = [&]() { UNROLL for (int j = 0; j < 4; j++) s.y[j] = y[j]; all[m] = s; };
    load();
    for (int a = 0; a < c.attempts; a++) {
        bool out = false, caught = false; double start = s.t;
        if (FULL && s.state & BACK) s.state &= ~BACK;
        else {
            R w = (R)s.mu; double h = s.h, h_max = c.longest/s.speed;
            if (FULL && s.due.pause > 0) h_max = fmin(h_max, s.due.pause);
            if (s.state & FRESH) { evaluate<R, 1>(f, y, x); rates(f, x, (R)y[3], w, km, k[0]); s.state &= ~FRESH; }
            UNROLL for (int i = 1; i < 7; i++) { stage<R, 4>(f, i, h, y, k, z); evaluate<R, 1>(f, z, x); rates(f, x, (R)z[3], w, km, k[i]); }
            // The weights e sum to zero: differences to the first rate keep float rounding out of the step choice
            R largest = 0, hr = (R)h;
            UNROLL for (int j = 0; j < 4; j++) { R e = 0; UNROLL for (int i = 1; i < 7; i++) e += f.e[i]*(k[i][j] - k[0][j]);
                R scale = (R)(j < 3 ? c.tolerance : c.tolerance*c.km*s.speed/c.weakest); largest = fmax(largest, fabs(hr*e)/scale); }
            // The controller of fortnum_ode_rk54_device, RK54_DORMAND_PRINCE_TUNED
            R low = fmax(largest, (R)1e-10), factor;
            if (s.state & (FIRST_STEP | AFTER_REJECT)) factor = (R)0.9*pow(low, (R)-0.2);
            else factor = (R)0.9*pow(low, (R)-0.14)*pow((R)s.previous, (R)0.08);
            factor = fmax((R)0.2, fmin((R)5, factor));
            s.h = fmin(h_max, h*(double)factor); s.steps++;
            if (largest > 1) { s.state |= AFTER_REJECT; continue; }
            s.previous = low; s.state = 0;
            out = z[0]*z[0] + z[1]*z[1] >= c.edge*c.edge;
            if (out) {            // the crossing on the cubic through both ends with their rates
                double lower = 0, upper = 1, q[4], v = 0;
                for (int i = 0; i < 50; i++) { v = 0.5*(lower + upper);
                    for (int j = 0; j < 4; j++) { double d = z[j] - y[j]; q[j] = (1 - v)*y[j] + v*z[j]
                        + v*(1 - v)*((1 - v)*(h*(double)k[0][j] - d) - v*(h*(double)k[6][j] - d)); }
                    if (q[0]*q[0] + q[1]*q[1] >= c.edge*c.edge) upper = v; else lower = v; }
                s.t += v*h; for (int j = 0; j < 4; j++) z[j] = q[j];
            } else s.t += h;
            if (FULL) {
                s.outer = sqrt(z[0]*z[0] + z[1]*z[1]);
                if (g.n) {
                    double before = s.depth; s.depth -= (s.t - start)*exchange_rate(g, s.outer, s.speed); caught = s.depth <= 0;
                    if (caught) { // the step ends where the depth is used up
                        double share = before/(before - s.depth); out = false; s.t = start + share*(s.t - start); s.state = FRESH;
                        UNROLL for (int j = 0; j < 4; j++) z[j] = (1 - share)*y[j] + share*z[j];
                        s.outer = sqrt(z[0]*z[0] + z[1]*z[1]);
                    }
                }
                s.swept += (double)atan2((R)(y[0]*z[1] - y[1]*z[0]), (R)(y[0]*z[0] + y[1]*z[1])); s.turns += y[3]*z[3] < 0;
                if (sum.on) tally_step<R>(sum, s.index % sum.batches, s.weight, p.m, c.km, s.mu, s.speed, y, z, start, s.t);
                s.span = s.t - start; s.inner = sqrt(y[0]*y[0] + y[1]*y[1]);
            }
            UNROLL for (int j = 0; j < 4; j++) { y[j] = z[j]; k[0][j] = k[6][j]; }
        }
        bool last = out || s.t >= c.t_max; int kind = out ? (c.outside ? AT_EDGE : END_LOST) : END_TIME;
        if (FULL && !out && p.on) {
            uint64_t k1 = p.k1 ^ (uint64_t)(s.index + 1); double span = draw(s.due, s.span, p.steps, p.k0, k1, &s.words);
            if (span > 0) {
                evaluate<R, 1>(f, y, x);
                double u = uniform(p.k0, k1, &s.words), r = fmin((1 - u)*s.inner + u*s.outer, 1.0), n[6], e[3], nu = 0;
                double b = (double)x.b, along = y[3]*b/c.km, q = r*p.cells;
                along *= s.speed/sqrt(along*along + 2*s.mu*b/c.km); // the motion keeps the speed, the scheme up to its error
                int i = (int)q; if (i > p.cells - 1) i = p.cells - 1; q -= i;
                UNROLL for (int j = 0; j < 3; j++) { const double* d = p.profile + i + j*(p.cells + 1); e[j] = d[0] + q*(d[1] - d[0]); }
                e[1] = fmax(e[1], p.coldest); e[2] = fmax(e[2], p.coldest);
                if (e[0] > 0) {
                    UNROLL for (int j = 0; j < 3; j++) normals(p.k0, k1, &s.words, n + 2*j);
                    UNROLL for (int part = 0; part < 2; part++) { double v = s.speed;
                        nu += collide(p, part, e[0], e[part + 1], span, n + 3*part, s.speed, along);
                        if (sum.on) atomicAdd(sum.at(part ? Q_IONS : Q_ELECTRONS, sum.shell_of(r), sum.bin(s.t), s.index % sum.batches),
                            s.weight*p.m*(v*v - s.speed*s.speed)/2); }
                }
                y[3] = c.km*along/b; s.mu = c.km*fmax(s.speed*s.speed - along*along, 0.0)/(2*b);
                s.due.pause = p.collision_share/fmax(nu, 2.2250738585072014e-308); s.state = FRESH;
                if (p.m*s.speed*s.speed/2 < p.thermal*e[2]) { last = true; kind = END_THERMAL; }
            }
        }
        if (caught && !last) { last = true; kind = CAUGHT; }
        if (!last) continue;
        evaluate<R, 1>(f, y, x); s.b = x.b; s.kind = kind;
        if (FULL && kind > 0) {
            s.prompt = out && fabs(s.swept) < 2*M_PI && s.turns < 2;
            if (sum.on) tally_end(sum, kind, s.index % sum.batches, s.weight, s.weight*p.m*s.speed*s.speed/2, s.prompt, y, s.t);
        }
        store(); m = atomicAdd(next, 1);
        if (m >= c.markers) { lane[id] = -1; return; }
        load();
    }
    store(); lane[id] = m; atomicAdd(active, 1);
}

// ---- steps of fixed length ----
template<class R> DEV void step(const field<R>& f, double h, R w, R km, double* y, double at[][4], point<R>* x, R k[][4])
{
    UNROLL for (int i = 0; i < 6; i++) { if (i) stage<R, 4>(f, i, h, y, k, at[i]); else UNROLL for (int j = 0; j < 4; j++) at[0][j] = y[j];
        evaluate<R, 2>(f, at[i], x[i]); rates(f, x[i], (R)at[i][3], w, km, k[i]); }
}
// y and its change d[4] with dx[6], from step `from` on. With `kept` every start of a step is stored.
template<class R> __global__ void forward(field<R> f, double km_, int n, int steps, const double* w_, const double* h_, const double* dx,
    double* y_, double* d_, double* kept)
{
    int id = blockIdx.x*blockDim.x + threadIdx.x; if (id >= n) return;
    double y[4], d[4], e[4], at[6][4]; R k[6][4], dk[6][4], v[6], w = (R)w_[id], km = (R)km_; point<R> x[6]; double h = h_[id];
    for (int j = 0; j < 4; j++) { y[j] = y_[4*id + j]; d[j] = d_[4*id + j]; }
    v[4] = (R)dx[6*id + 4]; v[5] = (R)dx[6*id + 5];
    for (int s = 0; s < steps; s++) {
        if (kept) for (int j = 0; j < 4; j++) kept[((size_t)s*4 + j)*n + id] = y[j];
        step(f, h, w, km, y, at, x, k);
        if (!kept) {
            UNROLL for (int i = 0; i < 6; i++) { stage<R, 4>(f, i, h, d, dk, e); UNROLL for (int j = 0; j < 4; j++) v[j] = (R)e[j];
                tangent(f, x[i], (R)at[i][3], w, km, v, dk[i]); }
            stage<R, 4>(f, 6, h, d, dk, e); for (int j = 0; j < 4; j++) d[j] = e[j];
        }
        stage<R, 4>(f, 6, h, y, k, e); for (int j = 0; j < 4; j++) y[j] = e[j];
    }
    for (int j = 0; j < 4; j++) { y_[4*id + j] = y[j]; d_[4*id + j] = d[j]; }
}
template<class R> __global__ void backward(field<R> f, double km_, int n, int steps, const double* w_, const double* h_, const double* kept,
    double* g_)
{
    int id = blockIdx.x*blockDim.x + threadIdx.x; if (id >= n) return;
    double y[4], at[6][4], g[6]; R k[6][4], back[6][6], w = (R)w_[id], km = (R)km_; point<R> x[6]; double h = h_[id];
    for (int j = 0; j < 6; j++) g[j] = g_[6*id + j];
    for (int s = steps - 1; s >= 0; s--) {
        for (int j = 0; j < 4; j++) y[j] = kept[((size_t)s*4 + j)*n + id];
        step(f, h, w, km, y, at, x, k);
        UNROLL for (int i = 5; i >= 0; i--) { R l[4];
            UNROLL for (int j = 0; j < 4; j++) { l[j] = f.a[6][i]*(R)g[j]; for (int m = i + 1; m < 6; m++) l[j] += f.a[m][i]*back[m][j];
                l[j] *= (R)h; }
            adjoint(f, x[i], (R)at[i][3], w, km, l, back[i]); }
        UNROLL for (int j = 0; j < 6; j++) { R a = 0; UNROLL for (int i = 0; i < 6; i++) a += back[i][j]; g[j] += (double)a; }
    }
    for (int j = 0; j < 6; j++) g_[6*id + j] = g[j];
}

// ---- steps of the implicit midpoint rule, boozer_mc_midpoint.f90 ----
struct orbit {                    // orbit_t of boozer_mc_gpu.f90. half: half the step [s], scale: size of u
    double birth[4], w, half, scale, place[4], t, energy; // place: at the end, energy over Z e
    double y[4], middle[4], z[4], past[3][4], swept;  // y: the place that is solved for
    int last, kind, prompt, age, tries, halved, turns, task; // last: number of steps
};
enum { START, STEP, CLOSE, FINISH }; // task: z at birth, a step, the place with z at the end, the energy
const int MOST = 15, HALVINGS = 8, FAILED = -3; // iterations of a step, halvings of it
const double NEAR = 1e-3;         // Newton's step below which its square is small enough

#define JET x.b, x.b_r, x.b_t, x.b_z, x.h[0], x.h[1], x.h[2], x.h[3], x.h[4], x.h[5], x.iota, x.g, x.i, x.g_s, x.i_s, x.chi, x.iota_s, x.g_ss, \
    x.i_ss, x.q, x.q_r, x.q_t, x.q_z, x.h[11], x.h[6], x.h[7], x.h[8], x.h[9], x.h[10]
#define OUT o, o + 1, o + 2, o + 3, o + 4, o + 5, o + 6, o + 7, o + 8, o + 9, o + 10, o + 11, o + 12, o + 13, o + 14, o + 15, \
    o + 16, o + 17, o + 18, o + 19, o + 20, o + 21, o + 22, o + 23, o + 24, o + 25, o + 26, o + 27, o + 28, o + 29, o + 30, o + 31, \
    o + 32, o + 33, o + 34, o + 35, o + 36, o + 37, o + 38, o + 39, o + 40, o + 41, o + 42, o + 43, o + 44, o + 45, o + 46, o + 47
// Canonical coordinates z at y and their rates v, with the derivatives dz[j], dv[j] of both by y[j]. zeta is the one of z
DEV void canonical(const double* y, double zeta, const point<float>& x, float w, float km, float psi_s, float* o)
{ boozer_canonical_radial_f32((float)y[0], (float)y[1], x.co, x.si, x.r, (float)y[3], w, (float)(y[2] - zeta), JET, km, psi_s, OUT); }
DEV void canonical(const double* y, double zeta, const point<double>& x, double w, double km, double psi_s, double* o)
{ boozer_canonical_radial_f64(y[0], y[1], x.co, x.si, x.r, y[3], w, y[2] - zeta, JET, km, psi_s, OUT); }

template<class R> __global__ void symplectic(field<R> f, double km_, double edge, int n, int lanes, int attempts, orbit* all, int* lane,
    int* next, int* active)
{
    int id = blockIdx.x*blockDim.x + threadIdx.x; if (id >= lanes) return;
    int m = lane[id]; if (m < 0) return;
    orbit s = all[m]; point<R> x; R o[48], km = (R)km_;
    for (int a = 0; a < attempts; a++) {
        evaluate<R, 2>(f, s.y, x);
        if (s.task == FINISH) {
            double b = x.b; s.energy = s.y[3]*b*(s.y[3]*b)/(2*km_) + s.w*b;
            all[m] = s; m = atomicAdd(next, 1);
            if (m >= n) { lane[id] = -1; return; }
            s = all[m]; continue;
        }
        canonical(s.y, s.task == START ? 0.0 : s.z[2], x, (R)s.w, km, f.psi_s, o);
        if (s.task == START) {
            UNROLL for (int i = 0; i < 4; i++) { s.z[i] = i == 2 ? s.y[2] : (double)o[i]; s.middle[i] = s.y[i]; }
            s.task = STEP; continue;
        }
        // Newton's step, without pivots: the matrix is near dz with 1 on the diagonal and G/psi_s at its end
        const R *z = o, *v = o + 4, *dz = o + 8, *dv = o + 24; R half = s.task == STEP ? (R)s.half : (R)0, q[4][4], d[4], move[4];
        UNROLL for (int i = 0; i < 4; i++) { d[i] = (i == 2 ? (R)0 : (R)s.z[i]) - z[i] + half*v[i];
            UNROLL for (int j = 0; j < 4; j++) q[i][j] = dz[4*j + i] - half*dv[4*j + i]; }
        UNROLL for (int k = 0; k < 3; k++) UNROLL for (int i = k + 1; i < 4; i++) { R e = q[i][k]/q[k][k]; d[i] -= e*d[k];
            UNROLL for (int j = k + 1; j < 4; j++) q[i][j] -= e*q[k][j]; }
        UNROLL for (int i = 3; i >= 0; i--) { UNROLL for (int j = i + 1; j < 4; j++) d[i] -= q[i][j]*d[j]; d[i] /= q[i][i]; }
        UNROLL for (int i = 0; i < 4; i++) { move[i] = v[i]; UNROLL for (int j = 0; j < 4; j++) move[i] += dv[4*j + i]*d[j];
            move[i] *= half; s.y[i] += (double)d[i]; }
        R far = fmax(fmax(fabs(d[0]), fabs(d[1])), fmax(fabs(d[2]), fabs(d[3])/(R)s.scale)); s.tries++;
        bool lost = !(s.y[0]*s.y[0] + s.y[1]*s.y[1] < 1.5); // also if it is not a number
        if (lost || !(far <= (R)NEAR)) {
            if (!lost && s.tries < MOST) continue;
            UNROLL for (int i = 0; i < 4; i++) s.y[i] = s.birth[i]; // again with half the step
            if (s.halved == HALVINGS) { s.kind = FAILED; s.task = FINISH; continue; }
            s.halved++; s.half /= 2; s.last *= 2; s.age = s.tries = s.turns = 0; s.swept = 0; s.prompt = 1; s.task = START; continue;
        }
        if (s.task == CLOSE) { UNROLL for (int i = 0; i < 4; i++) s.place[i] = s.y[i]; s.task = FINISH; continue; }
        if (s.prompt) {
            const double *p = s.middle, *c = s.y; s.swept += (double)atan2((R)(p[0]*c[1] - p[1]*c[0]), (R)(p[0]*c[0] + p[1]*c[1]));
            s.turns += p[3]*c[3] < 0; s.prompt = fabs(s.swept) < 2*M_PI && s.turns < 2;
        }
        if (s.y[0]*s.y[0] + s.y[1]*s.y[1] >= edge) { // on the way from the last middle
            double p = 0, c = 0, g = edge;
            for (int i = 0; i < 2; i++) { double e = s.y[i] - s.middle[i]; p += e*e; c += s.middle[i]*e; g -= s.middle[i]*s.middle[i]; }
            double share = g/(c + sqrt(c*c + p*g));
            for (int i = 0; i < 4; i++) s.place[i] = s.middle[i] + share*(s.y[i] - s.middle[i]);
            s.kind = END_LOST; s.t = s.half*(s.age ? 2*(s.age + share) - 1 : share); s.task = FINISH; continue;
        }
        UNROLL for (int i = 0; i < 4; i++) {
            // from birth to the first middle it is half a step
            double to = s.y[i], p0 = (s.age ? 1 : 2)*(to - s.middle[i]), p1 = s.past[0][i], p2 = s.past[1][i];
            s.past[2][i] = p2; s.past[1][i] = p1; s.past[0][i] = p0; s.middle[i] = to; s.z[i] += 2*(double)move[i];
            s.y[i] = s.age + 1 == s.last ? to + p0/2 : s.age == 0 ? to + p0 : s.age == 1 ? to + 2*p0 - p1 : to + 3*(p0 - p1) + p2;
        }
        s.age++; s.tries = 0;
        if (s.age == s.last) { s.kind = END_TIME; s.t = 2*s.half*s.age; s.prompt = 0; s.task = CLOSE; }
    }
    all[m] = s; lane[id] = m; atomicAdd(active, 1);
}

// ---- host ----
struct memory {                   // everything allocated by one call, freed at its end
    std::vector<void*> all; ~memory() { for (void* p : all) cudaFree(p); }
    template<class T> int make(T** p, size_t n) { void* q = nullptr; int e = (int)cudaMalloc(&q, n*sizeof(T)); *p = (T*)q; if (!e) all.push_back(q); return e; }
    template<class T> int copy(T** p, const T* from, size_t n) { int e = make(p, n); return e ? e : (int)cudaMemcpy(*p, from, n*sizeof(T), cudaMemcpyHostToDevice); }
    template<class R> int convert(R** p, const double* from, size_t n) { std::vector<R> v(from, from + n); return copy(p, v.data(), n); }
};
template<class T> int fetch(T* to, const T* from, size_t n) { return (int)cudaMemcpy(to, from, n*sizeof(T), cudaMemcpyDeviceToHost); }
const int BLOCK = 128;
int blocks(int n) { return (n + BLOCK - 1)/BLOCK; }

struct device { memory mem; bool single; field<float> f; field<double> d; };
template<class R> int fill(memory& mem, field<R>& f, const int* n, const double* p, const double* coef, const double* radial,
    const double* angular, const int* first, const double* profile, const double* low, const double* width, const double* a, const double* e)
{
    f.cells = n[0]; f.n1 = n[1]; f.n12 = n[1]*n[2]; f.start2 = n[4] - 1; f.start3 = n[5] - 1; f.nt = n[6]; f.nz = n[7]; f.per_nt = 1.0/n[6]; f.per_nz = 1.0/n[7];
    for (int i = 0; i < 3; i++) f.per[i] = p[i];
    f.axis = p[3]; f.psi_s = (R)p[4];
    for (int i = 0; i < P*P; i++) f.angular[i] = (R)(SCALE*angular[i]);
    for (int i = 0; i < 7; i++) { f.e[i] = (R)e[i]; for (int j = 0; j < 7; j++) f.a[i][j] = (R)a[i*7 + j]; }
    std::vector<int> start(first, first + n[0]); for (int& s : start) s -= 1;
    std::vector<double> inverse(width, width + n[0]); for (double& s : inverse) s = 1/s;
    std::vector<double> scaled(radial, radial + (size_t)P*P*n[0]); for (double& s : scaled) s *= SCALE;
    TRY(mem.convert(&f.coef, coef, (size_t)2*n[1]*n[2]*n[3])); TRY(mem.convert(&f.radial, scaled.data(), scaled.size()));
    TRY(mem.convert(&f.profile, profile, (size_t)12*n[0])); TRY(mem.copy(&f.low, low, n[0])); TRY(mem.copy(&f.per_width, inverse.data(), n[0]));
    TRY(mem.copy(&f.first, start.data(), n[0]));
    std::vector<double> chi(n[0], 0.0);
    for (int i = 1; i < n[0]; i++) { const double* c = profile + 12*(i - 1); chi[i] = chi[i - 1] + width[i - 1]*(c[0] + c[1]/2 + c[2]/3 + c[3]/4); }
    TRY(mem.convert(&f.chi, chi.data(), chi.size()));
    return 0;
}
// Markers and sums go to the card and come back
template<class R> int run(const field<R>& f, control c, plasma p, gas g, tally sum, marker* markers, int stop)
{
    memory mem; marker* all; int *lane, *next, *active; bool full = p.on || sum.on || g.n || c.outside;
    if (c.lanes > c.markers) c.lanes = c.markers;
    int l = c.lanes; std::vector<int> first(l); for (int i = 0; i < l; i++) first[i] = i;
    TRY(mem.copy(&all, markers, c.markers)); TRY(mem.copy(&lane, first.data(), l)); TRY(mem.copy(&next, &l, 1)); TRY(mem.make(&active, 1));
    if (p.on) { const double* from = p.profile; TRY(mem.copy(&p.profile, from, (size_t)3*(p.cells + 1))); }
    if (g.n) { const double* from = g.atoms; TRY(mem.copy(&g.atoms, from, g.n)); }
    size_t cells = (size_t)sum.n*sum.shells*sum.ages*sum.batches, lost = (size_t)6*sum.ages*sum.batches, alive = (size_t)2*(sum.ages + 1)*sum.batches;
    double *shell_ = sum.shell, *lost_ = sum.lost, *alive_ = sum.alive;
    if (sum.on) {
        const double *age = sum.age, *rate = sum.rate; TRY(mem.copy(&sum.age, age, sum.ages + 1));
        if (sum.rates) TRY(mem.copy(&sum.rate, rate, (size_t)sum.rates*(sum.n - Q_REACTION)*sum.shells));
        TRY(mem.copy(&sum.shell, shell_, cells)); TRY(mem.copy(&sum.lost, lost_, lost)); TRY(mem.copy(&sum.alive, alive_, alive));
    }
    // The last `stop` lanes do not wait for their slowest marker
    for (int left = l, once = 1; once || left > stop; once = 0) {
        TRY(cudaMemset(active, 0, sizeof(int)));
        if (full) follow<R, true><<<blocks(l), BLOCK>>>(f, c, p, g, sum, all, lane, next, active);
        else follow<R, false><<<blocks(l), BLOCK>>>(f, c, p, g, sum, all, lane, next, active);
        TRY(cudaGetLastError()); TRY(fetch(&left, active, 1));
    }
    TRY(fetch(markers, all, c.markers));
    if (sum.on) { TRY(fetch(shell_, sum.shell, cells)); TRY(fetch(lost_, sum.lost, lost)); TRY(fetch(alive_, sum.alive, alive)); }
    return 0;
}
template<class R> int run_symplectic(const field<R>& f, double km, double edge, int n, int lanes, int attempts, orbit* orbits)
{
    memory mem; orbit* all; int *lane, *next, *active, left = lanes < n ? lanes : n; lanes = left;
    std::vector<int> first(lanes); for (int i = 0; i < lanes; i++) first[i] = i;
    TRY(mem.copy(&all, orbits, n)); TRY(mem.copy(&lane, first.data(), lanes)); TRY(mem.copy(&next, &lanes, 1)); TRY(mem.make(&active, 1));
    while (left) {
        TRY(cudaMemset(active, 0, sizeof(int)));
        symplectic<R><<<blocks(lanes), BLOCK>>>(f, km, edge, n, lanes, attempts, all, lane, next, active);
        TRY(cudaGetLastError()); TRY(fetch(&left, active, 1));
    }
    return fetch(orbits, all, n);
}
// dx and d for the tangent, or l and g for the adjoint
template<class R> int path(const field<R>& f, double km, int n, int steps, const double* w, const double* h, double* y, const double* dx,
    double* d, const double* l, double* g)
{
    memory mem; double *w_, *h_, *y_, *x_, *d_, *kept = nullptr, *g_;
    std::vector<double> zero((size_t)6*n, 0.0), start((size_t)4*n, 0.0);
    if (dx) for (int i = 0; i < n; i++) for (int j = 0; j < 4; j++) start[4*i + j] = dx[6*i + j];
    TRY(mem.copy(&w_, w, n)); TRY(mem.copy(&h_, h, n)); TRY(mem.copy(&y_, y, (size_t)4*n)); TRY(mem.copy(&d_, start.data(), (size_t)4*n));
    TRY(mem.copy(&x_, dx ? dx : zero.data(), (size_t)6*n)); if (l) TRY(mem.make(&kept, (size_t)4*n*steps));
    forward<R><<<blocks(n), BLOCK>>>(f, km, n, steps, w_, h_, x_, y_, d_, kept); TRY(cudaGetLastError());
    if (l) {
        for (int i = 0; i < n; i++) for (int j = 0; j < 4; j++) zero[6*i + j] = l[4*i + j];
        TRY(mem.copy(&g_, zero.data(), (size_t)6*n));
        backward<R><<<blocks(n), BLOCK>>>(f, km, n, steps, w_, h_, kept, g_); TRY(cudaGetLastError());
        TRY(fetch(g, g_, (size_t)6*n));
    }
    TRY(fetch(y, y_, (size_t)4*n)); if (d) TRY(fetch(d, d_, (size_t)4*n));
    return 0;
}
}

extern "C" {
int boozer_gpu_create(int single, const int* n, const double* p, const double* coef, const double* radial, const double* angular,
    const int* first, const double* profile, const double* low, const double* width, const double* a, const double* e, void** handle)
{
    int count = 0; *handle = nullptr;
    if (cudaGetDeviceCount(&count) || !count) return -1;
    device* g = new (std::nothrow) device; if (!g) return 1;
    g->single = single;
    int status = single ? fill(g->mem, g->f, n, p, coef, radial, angular, first, profile, low, width, a, e)
        : fill(g->mem, g->d, n, p, coef, radial, angular, first, profile, low, width, a, e);
    if (status) delete g; else *handle = g;
    return status;
}
void boozer_gpu_destroy(void* handle) { delete (device*)handle; }
// Follows the markers until they end or need the host, those of the kind 0 go on in the next call. n: markers, lanes, attempts, collisions,
// cells of the profiles, species, steps between collisions, sums, size of a cell of them, shells, ages, batches, energies of the reaction
// rates, nodes of the atoms, ways outside, markers that may be left. p: control, mass, charge [C], thermal energy over T, share of the collision time, Coulomb
// logarithm, constant of the Debye length, lowest temperature and speed, lowest energy and spacing of the rates, keV/u over speed^2.
// species: mass, charge [C] and share of each
int boozer_gpu_run(void* handle, const int* n, const double* p, const double* species, const double* profile, const double* atoms,
    const double* age, const double* rate, const long long* key, void* markers, double* shell, double* lost, double* alive)
{
    device* d = (device*)handle; control c = {p[0], p[1], p[2], p[3], p[4], p[5], n[0], n[1], n[2], n[14]};
    plasma q = {}; tally sum = {}; gas g = {n[13], (double*)atoms, p[16]};
    q.on = n[3]; q.m = p[6]; q.q = p[7];
    if (q.on) {
        q.cells = n[4]; q.species = n[5]; q.steps = n[6]; q.profile = (double*)profile; if (q.species > SPECIES) return 1;
        for (int i = 0; i < q.species; i++) { q.mass[i] = species[3*i]; q.charge[i] = species[3*i + 1]; q.share[i] = species[3*i + 2]; }
        q.thermal = p[8]; q.collision_share = p[9]; q.logarithm = p[10]; q.debye = p[11]; q.coldest = p[12]; q.slowest = p[13];
        q.k0 = (uint64_t)key[0]; q.k1 = (uint64_t)key[1];
    }
    sum.on = n[7];
    if (sum.on) {
        sum.n = n[8]; sum.shells = n[9]; sum.ages = n[10]; sum.batches = n[11]; sum.rates = n[12]; sum.age = (double*)age;
        sum.rate = (double*)rate; sum.lowest = p[14]; sum.spacing = p[15]; sum.charge = p[7]; if (sum.n - Q_REACTION > CHANNELS) return 1;
        sum.shell = shell; sum.lost = lost; sum.alive = alive;
    }
    return d->single ? run(d->f, c, q, g, sum, (marker*)markers, n[15]) : run(d->d, c, q, g, sum, (marker*)markers, n[15]);
}
// Follows all orbits to their end or the edge of s by the implicit midpoint rule
int boozer_gpu_symplectic(void* handle, int n, int lanes, int attempts, double km, double edge, void* orbits)
{
    device* d = (device*)handle; orbit* o = (orbit*)orbits;
    return d->single ? run_symplectic(d->f, km, edge, n, lanes, attempts, o) : run_symplectic(d->d, km, edge, n, lanes, attempts, o);
}
int boozer_gpu_jvp(void* handle, int n, int steps, double km, const double* w, const double* h, double* y, const double* dx, double* dy)
{
    device* g = (device*)handle;
    return g->single ? path(g->f, km, n, steps, w, h, y, dx, dy, nullptr, nullptr) : path(g->d, km, n, steps, w, h, y, dx, dy, nullptr, nullptr);
}
int boozer_gpu_vjp(void* handle, int n, int steps, double km, const double* w, const double* h, double* y, const double* l, double* x)
{
    device* g = (device*)handle;
    return g->single ? path(g->f, km, n, steps, w, h, y, nullptr, nullptr, l, x) : path(g->d, km, n, steps, w, h, y, nullptr, nullptr, l, x);
}
}

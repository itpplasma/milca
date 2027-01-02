// The orbits of boozer_mc.f90 and boozer_mc_path.f90 on one GPU: the same field (the tables of
// boozer_mc_path.f90), the same generated equations (milca_boozer_orbit_leaves.cuh) and the same steps.
// This file holds interpolation, steps and the order of the work alone. Place and time are always double.
// Rates and field are in R, float or double: a rate in float is added to a place in double.
// Every thread follows one marker and takes the next one when its marker has ended.
#include <cmath>
#include <cstdio>
#include <new>
#include <vector>
#include "milca_boozer_orbit_leaves.cuh"
#define TRY(call) do { int e_ = (int)(call); if (e_) { fprintf(stderr, "boozer_mc_gpu.cu:%d error %d\n", __LINE__, e_); \
    return e_; } } while (0)
#define DEV __device__ __forceinline__
#define UNROLL _Pragma("unroll")

namespace {
const int P = 6;                  // B-splines in a cell, degree 5
// 120 times a B-spline of degree 5 on equal cells has whole numbers as coefficients, which float holds
// exactly. Rounded ones leave jumps of |B| between the cells and double the energy error of float rates.
const double SCALE = 120;
enum { END_TIME = 1, END_LOST = 3 };

template<class R> struct field {
    int cells, n1, n12, start2, start3, nt, nz; // start: first coefficient of the window in cell 0
    double per[3], axis, per_nt, per_nz; R psi_s;
    R *coef, *radial, *profile; double *low, *per_width; int *first;
    R angular[P*P], a[7][7], e[7];  // a[i][j]: weight of rate j in stage i
};
template<class R> struct point {
    R co, si, r, b, b_r, b_t, b_z, q, q_r, q_t, q_z, h[11], iota, g, i, iota_s, g_s, i_s, g_ss, i_ss;
};                                // h: b_rr b_rt b_rz b_tt b_tz b_zz q_rt q_rz q_tt q_tz q_zz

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
// Field at y. Sums run over the differences of the coefficients to one of them: the derivatives are
// then as exact as the variation in a cell allows, not as exact as the field itself.
template<class R, int ORDER> DEV void evaluate(const field<R>& f, const double* y, point<R>& x)
{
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
            const R* l = base + 2*(j*f.n1 + (size_t)k*f.n12);
            UNROLL for (int m = 0; m < 2; m++) {
                R p0 = 0, p1 = 0, p2 = 0;
                UNROLL for (int i = 0; i < P; i++) { R e = l[2*i + m] - o[m]; p0 += b1[i]*e;
                    if (m == 0 || ORDER > 1) p1 += d1[i]*e; if (m == 0 && ORDER > 1) p2 += s1[i]*e; }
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
        x.h[10] = hz*hz*z[1][9];
    }
    const R* p = f.profile + 12*c; R n = (R)f.per_width[c], q = (R)((s - f.low[c])*f.per_width[c]), val[3], der[3], two[3];
    UNROLL for (int m = 0; m < 3; m++, p += 4) { val[m] = p[0] + q*(p[1] + q*(p[2] + q*p[3]));
        der[m] = n*(p[1] + q*(2*p[2] + 3*q*p[3])); two[m] = n*n*(2*p[2] + 6*q*p[3]); }
    x.iota = val[0]; x.g = val[1]; x.i = val[2]; x.iota_s = der[0]; x.g_s = der[1]; x.i_s = der[2]; x.g_ss = two[1]; x.i_ss = two[2];
}
// Place of stage i: the sum of the rates in R, the addition to the place in double
template<class R, int N> DEV void stage(const field<R>& f, int i, double h, const double* y, const R k[][N], double* z)
{
    R hr = (R)h;
    UNROLL for (int m = 0; m < 4; m++) { R s = 0; UNROLL for (int j = 0; j < i; j++) s += f.a[i][j]*k[j][m]; z[m] = y[m] + (double)(hr*s); }
}

// ---- markers until they end ----
template<class R> struct lanes {  // one entry per thread, the place and the first rate by component
    double *y, *t, *h; R *k; float *previous; int *marker, *state;
};
struct births { double *y, *w, *v; };
struct ends { int *kind, *steps; double *t, *y, *b; };
struct control { double km, t_max, tolerance, edge, weakest, longest; int markers, lanes, attempts; };
enum { FRESH = 1, FIRST_STEP = 2, AFTER_REJECT = 4 };

template<class R> __global__ void follow(field<R> f, control c, lanes<R> s, births b, ends o, int* next, int* active)
{
    int id = blockIdx.x*blockDim.x + threadIdx.x, n = c.lanes; if (id >= n) return;
    int m = s.marker[id]; if (m < 0) return;
    double y[4], z[4], t = s.t[id], h = s.h[id]; R k[7][4], km = (R)c.km, previous = s.previous[id]; int state = s.state[id];
    for (int j = 0; j < 4; j++) { y[j] = s.y[id + j*n]; k[0][j] = s.k[id + j*n]; }
    point<R> x; int steps = o.steps[m];
    for (int a = 0; a < c.attempts && m >= 0; a++) {
        R w = (R)b.w[m]; double speed = b.v[m], h_max = c.longest/speed;
        if (state & FRESH) { evaluate<R, 1>(f, y, x); rates(f, x, (R)y[3], w, km, k[0]); state &= ~FRESH; }
        UNROLL for (int i = 1; i < 7; i++) { stage<R, 4>(f, i, h, y, k, z); evaluate<R, 1>(f, z, x); rates(f, x, (R)z[3], w, km, k[i]); }
        // The weights e sum to zero: differences to the first rate keep float rounding out of the step choice
        R largest = 0, hr = (R)h;
        UNROLL for (int j = 0; j < 4; j++) { R e = 0; UNROLL for (int i = 1; i < 7; i++) e += f.e[i]*(k[i][j] - k[0][j]);
            R scale = (R)(j < 3 ? c.tolerance : c.tolerance*c.km*speed/c.weakest); largest = fmax(largest, fabs(hr*e)/scale); }
        // The controller of fortnum_ode_rk54_device, RK54_DORMAND_PRINCE_TUNED
        R low = fmax(largest, (R)1e-10), factor;
        if (state & (FIRST_STEP | AFTER_REJECT)) factor = (R)0.9*pow(low, (R)-0.2);
        else factor = (R)0.9*pow(low, (R)-0.14)*pow(previous, (R)0.08);
        factor = fmax((R)0.2, fmin((R)5, factor));
        double h_next = fmin(h_max, h*(double)factor), before = h; h = h_next; steps++;
        if (largest > 1) { state |= AFTER_REJECT; continue; }
        previous = low; state = 0;
        bool out = z[0]*z[0] + z[1]*z[1] >= c.edge*c.edge, last = out || t + before >= c.t_max;
        if (out) {                // the crossing on the cubic through both ends with their rates
            double lower = 0, upper = 1, p[4], v = 0;
            for (int i = 0; i < 50; i++) { v = 0.5*(lower + upper);
                for (int j = 0; j < 4; j++) { double d = z[j] - y[j]; p[j] = (1 - v)*y[j] + v*z[j]
                    + v*(1 - v)*((1 - v)*(before*(double)k[0][j] - d) - v*(before*(double)k[6][j] - d)); }
                if (p[0]*p[0] + p[1]*p[1] >= c.edge*c.edge) upper = v; else lower = v; }
            t += v*before; for (int j = 0; j < 4; j++) z[j] = p[j];
        } else t += before;
        UNROLL for (int j = 0; j < 4; j++) { y[j] = z[j]; k[0][j] = k[6][j]; }
        if (!last) continue;
        evaluate<R, 1>(f, y, x);
        o.kind[m] = out ? END_LOST : END_TIME; o.t[m] = t; o.b[m] = x.b; o.steps[m] = steps;
        for (int j = 0; j < 4; j++) o.y[4*m + j] = y[j];
        m = atomicAdd(next, 1);
        if (m >= c.markers) { m = -1; break; }
        for (int j = 0; j < 4; j++) y[j] = b.y[4*m + j];
        t = 0; h = c.longest/b.v[m]/4; state = FRESH | FIRST_STEP; previous = 1; steps = 0;
    }
    s.marker[id] = m; if (m < 0) return;
    o.steps[m] = steps; s.t[id] = t; s.h[id] = h; s.previous[id] = previous; s.state[id] = state;
    for (int j = 0; j < 4; j++) { s.y[id + j*n] = y[j]; s.k[id + j*n] = k[0][j]; }
    atomicAdd(active, 1);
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
    return 0;
}
template<class R> int run(const field<R>& f, control c, const double* y, const double* w, const double* v, int* kind, double* t,
    double* y_end, double* b, int* steps)
{
    memory mem; lanes<R> s; births o; ends e; int *next, *active, n = c.markers;
    if (c.lanes > n) c.lanes = n;
    int l = c.lanes;
    TRY(mem.copy(&o.y, y, (size_t)4*n)); TRY(mem.copy(&o.w, w, n)); TRY(mem.copy(&o.v, v, n));
    TRY(mem.make(&e.kind, n)); TRY(mem.make(&e.steps, n)); TRY(mem.make(&e.t, n)); TRY(mem.make(&e.y, (size_t)4*n)); TRY(mem.make(&e.b, n));
    TRY(cudaMemset(e.steps, 0, n*sizeof(int))); TRY(cudaMemset(e.kind, 0, n*sizeof(int)));
    std::vector<double> ys((size_t)4*l), h(l); std::vector<int> marker(l), state(l, FRESH | FIRST_STEP); std::vector<float> one(l, 1.0f);
    for (int i = 0; i < l; i++) { marker[i] = i; h[i] = c.longest/v[i]/4; for (int j = 0; j < 4; j++) ys[i + (size_t)j*l] = y[4*i + j]; }
    TRY(mem.copy(&s.y, ys.data(), (size_t)4*l)); TRY(mem.copy(&s.h, h.data(), l)); TRY(mem.copy(&s.marker, marker.data(), l));
    TRY(mem.copy(&s.state, state.data(), l)); TRY(mem.copy(&s.previous, one.data(), l)); TRY(mem.make(&s.k, (size_t)4*l)); TRY(mem.make(&s.t, l));
    TRY(cudaMemset(s.t, 0, l*sizeof(double))); TRY(cudaMemset(s.k, 0, (size_t)4*l*sizeof(R)));
    TRY(mem.copy(&next, &l, 1)); TRY(mem.make(&active, 1));
    for (int left = l; left > 0;) {
        TRY(cudaMemset(active, 0, sizeof(int)));
        follow<R><<<blocks(l), BLOCK>>>(f, c, s, o, e, next, active);
        TRY(cudaGetLastError()); TRY(fetch(&left, active, 1));
    }
    TRY(fetch(kind, e.kind, n)); TRY(fetch(steps, e.steps, n)); TRY(fetch(t, e.t, n)); TRY(fetch(y_end, e.y, (size_t)4*n)); TRY(fetch(b, e.b, n));
    return 0;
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
int boozer_gpu_run(void* handle, const int* n, const double* p, const double* y, const double* w, const double* v, int* kind, double* t,
    double* y_end, double* b, int* steps)
{
    device* g = (device*)handle; control c = {p[0], p[1], p[2], p[3], p[4], p[5], n[0], n[1], n[2]};
    return g->single ? run(g->f, c, y, w, v, kind, t, y_end, b, steps) : run(g->d, c, y, w, v, kind, t, y_end, b, steps);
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

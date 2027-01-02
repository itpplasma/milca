// The nonlinear flux tube of gk_tube_nonlinear.f90 on one GPU, with its tangent and adjoint
// (gk_tube_gradient.f90): the same equations, tables and generated pointwise formulas
// (milca_gk_tube_leaves.cuh). This file holds loops, transforms and sums alone. It is compiled
// once per precision, GK_DOUBLE selects double. Sums along the line and over modes are always double.
// State: q[z][mu][v][k_y][k_x], k_x in the order of the transform. A slab is one (v, mu, z), a field one (mu, z).
#include <cufft.h>
#include <cmath>
#include <cstdio>
#include <map>
#include <new>
#include <limits>
#include <vector>
#include "milca_gk_tube_leaves.cuh"

#ifdef GK_DOUBLE
typedef double real; typedef cufftDoubleComplex cplx;
#define NAME(n) n##_f64
#define FFT_C2C CUFFT_Z2Z
#define FFT_C2R CUFFT_Z2D
#define FFT_R2C CUFFT_D2Z
#define execC2C cufftExecZ2Z
#define execC2R cufftExecZ2D
#define execR2C cufftExecD2Z
#else
typedef float real; typedef cufftComplex cplx;
#define NAME(n) n##_f32
#define FFT_C2C CUFFT_C2C
#define FFT_C2R CUFFT_C2R
#define FFT_R2C CUFFT_R2C
#define execC2C cufftExecC2C
#define execC2R cufftExecC2R
#define execR2C cufftExecR2C
#endif
#define GPU __global__ static void
#define TRY(call) do { int e_ = (int)(call); if (e_) { fprintf(stderr, "gk_tube_gpu.cu:%d error %d\n", __LINE__, e_); \
    return e_; } } while (0)

namespace {
struct dims { int nx, ny, nv, nmu, nz, nkx, nky, modes, fields, slabs; };
// Tables on the card, and the parameters of a right-hand side
struct tables {
    dims d;
    real *kx, *ky, *v, *mu, *bmag, *dbdz, *dv, *hvk, *v2_rest, *w, *sf, *j0, *den, *cvd, *gbd, *hyp, *endw, *fluxfac, *wave;
    real *lv, *ly, *j1, *k2, *vp; // collisions: operators in v and, per z, in mu, J1, k_perp^2 rho^2, v_perp(z, mu)
    double *zonal;             // wz/(den avgden): <phi> from the density of the lines k_y = 0
    int *base, *length, *stride; // point of a chain -> buffer element of the first velocity, points of its chain, elements to the next velocity
    int *place, *span;           // (z, mode) -> buffer element of the first velocity, elements to the next one
    real gradpar, tau, fprim, tprim, kxfac, nu, vt, zt, source; // source: charge density of the species
    bool v2_hermite;
};
int blocks(size_t n, int b) { return (int)((n + b - 1)/b); }
// Kernels that couple the nodes in v: a block takes wide(t, bytes) modes times n_v, thread (a, j) the node a of mode j,
// with bytes of shared memory per mode. 512 threads leave each 128 registers
enum { SHARED = 48*1024 }; // what every card gives a block
int wide(const tables& t, size_t bytes) { int n = 512/t.d.nv; if (n > 32) n = 32; if (n*bytes > SHARED) n = SHARED/bytes; return n < 1 ? 1 : n; }
#define COLUMNS int j = threadIdx.x%wide_, a = threadIdx.x/wide_
#define EACH(n) size_t i = (size_t)blockIdx.x*blockDim.x + threadIdx.x; if (i >= (size_t)(n)) return

// ---- field equation ----
// n = int J0 G F_M, and with c += source (int J0 G F_M), c += source (int v_par J0 G F_M) of one species
GPU charge(tables t, int wide_, int first, const cplx* q, cplx* n, cplx* c)
{
    extern __shared__ real part[]; const dims& d = t.d; COLUMNS; int m = blockIdx.x*wide_ + j, z = blockIdx.y, count = c ? 4 : 2;
    if (m < d.modes) { real r[4] = {0};
        for (int b = 0; b < d.nmu; b++) { int f = z*d.nmu + b, s = f*d.nv + a; real j0 = t.j0[(size_t)f*d.modes + m]; cplx g = q[(size_t)s*d.modes + m], x;
            NAME(gk_tube_density)(g.x, g.y, j0, t.w[s], &x.x, &x.y); r[0] += x.x; r[1] += x.y;
            if (c) { NAME(gk_tube_current)(g.x, g.y, t.v[a], t.vt, j0, t.w[s], &x.x, &x.y); r[2] += x.x; r[3] += x.y; } }
        for (int e = 0; e < count; e++) part[(e*d.nv + a)*wide_ + j] = r[e]; }
    __syncthreads(); if (a > 0 || m >= d.modes) return;
    double r[4] = {0}; for (int e = 0; e < count; e++) for (int k = 0; k < d.nv; k++) r[e] += part[(e*d.nv + k)*wide_ + j];
    size_t i = (size_t)z*d.modes + m; if (!c) { n[i].x = r[0]; n[i].y = r[1]; return; }
    cplx x = {0, 0}, y = {0, 0}; if (!first) { x = n[i]; y = c[i]; }
    n[i].x = x.x + t.source*r[0]; n[i].y = x.y + t.source*r[1]; c[i].x = y.x + t.source*r[2]; c[i].y = y.y + t.source*r[3];
}
GPU shared_fields(int modes, int points, int magnetic, const real* den, const real* skin, const cplx* n, const cplx* c, cplx* phi, cplx* apar)
{
    EACH(points); cplx p = {0, 0}, a = {0, 0};
    if (i%modes) { NAME(gk_tube_potential)(n[i].x, n[i].y, 0, 0, 0, den[i], &p.x, &p.y);
        if (magnetic) NAME(gk_tube_induction)(c[i].x, c[i].y, skin[i], &a.x, &a.y); }
    phi[i] = p; apar[i] = a;
}
GPU zonal_mean(tables t, const cplx* n, double2* mean)
{
    EACH(t.d.nkx); double2 sum = {0, 0};
    for (int z = 0; z < t.d.nz; z++) { double w = t.zonal[z*t.d.nkx + i]; cplx c = n[(size_t)z*t.d.modes + i];
        sum.x += w*c.x; sum.y += w*c.y; }
    mean[i] = sum;
}
GPU potential(tables t, const cplx* n, const double2* mean, cplx* phi)
{
    const dims& d = t.d; EACH(d.nz*d.modes);
    int m = i%d.modes; cplx r = {0, 0};
    if (m > 0) { double2 a = {0, 0}; if (m < d.nkx) a = mean[m];
        NAME(gk_tube_potential)(n[i].x, n[i].y, (real)a.x, (real)a.y, t.tau, t.den[i], &r.x, &r.y); }
    phi[i] = r;
}
// ---- linear terms ----
__device__ cplx h_of(const tables& t, const cplx* q, const cplx* phi, const cplx* apar, int s, int m)
{
    const dims& d = t.d; int f = s/d.nv; size_t zm = (size_t)(f/d.nmu)*d.modes + m; cplx c = q[(size_t)s*d.modes + m], p = phi[zm], o = apar[zm], h;
    NAME(gk_tube_total)(c.x, c.y, p.x, p.y, o.x, o.y, t.v[s%d.nv], t.vt, t.zt, t.j0[(size_t)f*d.modes + m], t.sf[s], &h.x, &h.y); return h;
}
GPU total(tables t, const cplx* q, const cplx* phi, const cplx* apar, cplx* h) { const dims& d = t.d; EACH((size_t)d.slabs*d.modes); h[i] = h_of(t, q, phi, apar, i/d.modes, i%d.modes); }
// Points of all chains of one length lie together, buffer[point][mu][v][chain], so that neighbouring modes stay neighbours
__device__ size_t chained(const tables& t, size_t zm, int velocity) { return t.place[zm] + (size_t)velocity*t.span[zm]; }
// u = h from q and its fields, or q itself without fields
GPU gather(tables t, const cplx* q, const cplx* phi, const cplx* apar, cplx* u)
{
    const dims& d = t.d; EACH((size_t)d.slabs*d.modes); int m = i%d.modes, s = i/d.modes, n = d.nmu*d.nv;
    u[chained(t, (size_t)(s/n)*d.modes + m, s%n)] = phi ? h_of(t, q, phi, apar, s, m) : q[i];
}
// Streaming with its filter in the space of waves along the chain. sign -1: adjoint. stream, filter: weights
GPU waves(tables t, int wide_, real sign, real stream, real filter, const cplx* u, cplx* r)
{
    extern __shared__ cplx g[]; const dims& d = t.d; COLUMNS; int c = blockIdx.x*wide_ + j, b = blockIdx.y; bool on = c < d.nz*d.modes;
    int n = on ? t.length[c] : 0; size_t at = on ? t.base[c] + (size_t)(b*d.nv + a)*t.stride[c] : 0; if (on) g[a*wide_ + j] = u[at];
    __syncthreads(); if (!on) return;
    real k = t.wave[2*c], size = t.wave[2*c + 1]; cplx x = g[a*wide_ + j], y; real fx = 0, fy = 0;
    NAME(gk_tube_stream)(x.x, x.y, k, sign*t.v[a], t.gradpar, &y.x, &y.y);
    for (int e = 0; e < d.nv; e++) { cplx o = g[e*wide_ + j]; real w = t.hvk[a + e*d.nv]; fx += w*o.x; fy += w*o.y; }
    y.x = (stream*y.x + filter*size*fx)/n; y.y = (stream*y.y + filter*size*fy)/n;
    r[at] = y;
}
#define POINT int m = i%d.modes, s = i/d.modes, f = s/d.nv, a = s%d.nv, b = f%d.nmu, z = f/d.nmu; \
    size_t zm = (size_t)z*d.modes + m; int y = m/d.nkx
// Terms that couple the nodes of one (z, mode): mirror force and Dougherty collisions, symmetric in h, with all terms at a point.
// RATE: out = rate of q. COLLIDE: out = its collisions alone. ADJOINT: q is the adjoint state, back the argument of its field equation.
// str: streaming in the order of the chains. room: global memory for h where shared memory is too small, or 0
enum { RATE, COLLIDE, ADJOINT };
GPU velocity(tables t, int wide_, int what, real damp, const cplx* q, const cplx* phi, const cplx* apar, const cplx* str, cplx* out, cplx* back, cplx* room)
{
    extern __shared__ cplx memory[]; const dims& d = t.d; COLUMNS; int m = blockIdx.x*wide_ + j, z = blockIdx.y, nv = d.nv, row = room ? d.modes : wide_;
    bool on = m < d.modes, hit = t.nu > 0; size_t zm = (size_t)z*d.modes + m;
    cplx* g = room ? room + (size_t)z*d.nmu*nv*d.modes + blockIdx.x*wide_ : memory; real* part = (real*)(room ? memory : memory + d.nmu*nv*wide_); real* mean = part + 6*nv*wide_;
    if (on) { real r[6] = {0};
        for (int b = 0; b < d.nmu; b++) { int f = z*d.nmu + b, s = f*nv + a; cplx h = what == ADJOINT ? q[(size_t)s*d.modes + m] : h_of(t, q, phi, apar, s, m); g[(b*nv + a)*row + j] = h;
            if (!hit) continue;
            real x[6]; NAME(gk_tube_moment)(h.x, h.y, t.v[a], t.mu[b], t.bmag[z], t.vp[f], t.j0[(size_t)f*d.modes + m], t.j1[(size_t)f*d.modes + m], t.w[s], x, x + 1, x + 2, x + 3, x + 4, x + 5);
            for (int e = 0; e < 6; e++) r[e] += x[e]; }
        for (int e = 0; hit && e < 6; e++) part[(e*nv + a)*wide_ + j] = r[e]; }
    __syncthreads();
    if (hit) { for (int e = a; on && e < 6; e += nv) { double r = 0; for (int k = 0; k < nv; k++) r += part[(e*nv + k)*wide_ + j]; mean[e*wide_ + j] = r; }
        __syncthreads(); }
    if (!on) return;
    for (int b = 0; b < d.nmu; b++) { int f = z*d.nmu + b, s = f*nv + a; size_t i = (size_t)s*d.modes + m; cplx h = g[(b*nv + a)*row + j], o = {0, 0}, x = {0, 0}, w = {0, 0}, r = {0, 0}, e = {0, 0}, l = {0, 0};
        if (m == 0) { out[i] = r; if (back) back[i] = r; continue; }
        for (int k = 0; k < nv; k++) { cplx c = g[(b*nv + k)*row + j]; real u = t.dv[a + k*nv]; o.x += u*c.x; o.y += u*c.y; if (hit) { u = t.lv[a + k*nv]; x.x += u*c.x; x.y += u*c.y; } }
        real j0 = t.j0[(size_t)f*d.modes + m], ky = t.ky[m/d.nkx]; const real* c = mean + j;
        if (hit) { for (int k = 0; k < d.nmu; k++) { real u = t.ly[(z*d.nmu + k)*d.nmu + b]; cplx n = g[(k*nv + a)*row + j]; w.x += u*n.x; w.y += u*n.y; }
            NAME(gk_tube_collide)(h.x, h.y, x.x, x.y, w.x, w.y, c[0], c[wide_], c[2*wide_], c[3*wide_], c[4*wide_], c[5*wide_], t.v[a], t.mu[b], t.bmag[z],
                t.vp[f], j0, t.j1[(size_t)f*d.modes + m], t.sf[s], t.k2[zm], t.nu, &l.x, &l.y); }
        if (what != COLLIDE) { cplx n = q[i], k = str[chained(t, zm, b*nv + a)];
            if (t.v2_hermite) { cplx y = {0, 0}; for (int e = 0; e < nv; e++) { cplx c = g[(b*nv + e)*row + j]; real u = t.v2_rest[a + e*nv]; y.x += u*c.x; y.y += u*c.y; } // as gk_nl_v2_rest
                real u = what == RATE ? t.cvd[zm] : -t.cvd[zm]; k.x += u*y.y; k.y -= u*y.x; }
            if (what == RATE) { cplx p = phi[zm], v = apar[zm]; NAME(gk_tube_rate)(n.x, n.y, h.x, h.y, p.x, p.y, v.x, v.y, o.x, o.y, k.x, k.y, t.v[a], t.vt, t.mu[b], t.bmag[z], t.dbdz[z], t.gradpar,
                t.cvd[zm], t.gbd[zm], ky, t.fprim, t.tprim, j0, t.sf[s], t.hyp[m], damp*t.endw[zm], &r.x, &r.y); }
            else NAME(gk_tube_adjoint)(n.x, n.y, o.x, o.y, k.x, k.y, t.v[a], t.zt, t.mu[b], t.bmag[z], t.dbdz[z], t.gradpar, t.cvd[zm], t.gbd[zm],
                ky, t.fprim, t.tprim, t.hyp[m], damp*t.endw[zm], &r.x, &r.y, &e.x, &e.y); }
        out[i].x = r.x + l.x; out[i].y = r.y + l.y; if (back) { back[i].x = e.x + l.x; back[i].y = e.y + l.y; } }
}
// Derivative in the gradients, in d_perp and, with str, in the filter: out = drive(fprim, tprim) - dhyp hyp q + dfil str
GPU parameters(tables t, real fprim, real tprim, real dhyp, real dfil, const cplx* q, const cplx* phi, const cplx* apar, const cplx* str, cplx* out)
{
    const dims& d = t.d; EACH((size_t)d.slabs*d.modes); POINT;
    cplx p = phi[zm], o = apar[zm], r = {0, 0};
    if (m > 0) { NAME(gk_tube_drive)(p.x, p.y, o.x, o.y, t.v[a], t.vt, t.mu[b], t.bmag[z], t.ky[y], fprim, tprim, t.j0[(size_t)f*d.modes + m], t.sf[s], &r.x, &r.y);
        r.x -= dhyp*t.hyp[m]*q[i].x; r.y -= dhyp*t.hyp[m]*q[i].y; if (str) { cplx k = str[chained(t, zm, b*d.nv + a)]; r.x += dfil*k.x; r.y += dfil*k.y; } }
    out[i] = r;
}
// ---- bracket: lines in x for the kept k_y, then lines in y, in the order (x, slab, y) ----
GPU chi_of(tables t, const cplx* phi, cplx* chi)
{
    const dims& d = t.d; EACH((size_t)d.fields*d.modes);
    int m = i%d.modes, f = i/d.modes; real j0 = t.j0[i]; cplx p = phi[(size_t)(f/d.nmu)*d.modes + m];
    chi[i].x = j0*p.x; chi[i].y = j0*p.y;
}
GPU spread(tables t, int n, const cplx* s, cplx* dx, cplx* dy)
{
    const dims& d = t.d; EACH((size_t)(d.ny/2 + 1)*n*d.nx);
    int x = i%d.nx, e = (i/d.nx)%n, j = i/d.nx/n, mx = (d.nkx - 1)/2, k = x <= mx ? x : x - (d.nx - d.nkx);
    cplx a = {0, 0}, b = {0, 0};
    if (j < d.nky && (x <= mx || k > mx)) { cplx c = s[((size_t)e*d.nky + j)*d.nkx + k]; real kx = t.kx[k], ky = t.ky[j];
        if (j == 0 && k > mx) { c = s[(size_t)e*d.nky*d.nkx + d.nkx - k]; c.y = -c.y; } // real line
        a.x = -kx*c.y; a.y = kx*c.x; b.x = -ky*c.y; b.y = ky*c.x; }
    dx[i] = a; dy[i] = b;
}
// shared: that many neighbouring slabs share one field of b, less vt v times the field with the gradient (ax, ay) if given
GPU product(tables t, int n, int nb, int first, int shared, real scale, const real* gx, const real* gy, const real* px, const real* py, const real* ax, const real* ay, real* out)
{
    const dims& d = t.d; EACH((size_t)d.ny*n*d.nx);
    int x = i%d.nx, e = (i/d.nx)%n; size_t y = i/d.nx/n, at = (y*nb + (e + first)/shared)*d.nx + x;
    real u = px[at], w = py[at]; if (ax) NAME(gk_tube_frame)(px[at], py[at], ax[at], ay[at], t.v[(e + first)%d.nv], t.vt, &u, &w);
    NAME(gk_tube_bracket)(gx[i], gy[i], u, w, scale, &out[i]);
}
GPU collect(tables t, int n, int first, int by_sf, const cplx* u, cplx* out)
{
    const dims& d = t.d; EACH((size_t)n*d.modes);
    int m = i%d.modes, e = i/d.modes, k = m%d.nkx, j = m/d.nkx, mx = (d.nkx - 1)/2;
    if (m == 0) return;
    cplx c = u[((size_t)j*n + e)*d.nx + (k <= mx ? k : k + d.nx - d.nkx)]; real f = by_sf ? 1/(t.zt*t.sf[first + e]) : 1;
    out[i].x += f*c.x; out[i].y += f*c.y;
}
GPU largest(int n, const real* a, real* block)
{
    int chunk = 64; size_t from = (size_t)(blockIdx.x*blockDim.x + threadIdx.x)*chunk; if (from >= (size_t)n) return;
    real r = 0; for (size_t i = from; i < from + chunk && i < (size_t)n; i++) r = fmax(r, fabs(a[i]));
    block[from/chunk] = r;
}
// ---- time step and sums ----
GPU combine(size_t n, real c, const cplx* a, const cplx* b, cplx* out)
{ EACH(n); cplx x = a[i], y = b[i]; out[i].x = x.x + c*y.x; out[i].y = x.y + c*y.y; }
// A stage of RK4: sum += b r (from the old state at the first), next stage = old + a r
GPU stage(size_t n, int first, int last, real a, real b, const cplx* old, const cplx* r, cplx* sum, cplx* next)
{
    EACH(n); cplx o = old[i], k = r[i], c = first ? o : sum[i]; sum[i].x = c.x + b*k.x; sum[i].y = c.y + b*k.y;
    if (!last) { next[i].x = o.x + a*k.x; next[i].y = o.y + a*k.y; }
}
GPU real_lines(tables t, cplx* q)
{
    const dims& d = t.d; EACH((size_t)d.slabs*((d.nkx + 1)/2)); int half = (d.nkx + 1)/2, k = i%half, o = (d.nkx - k)%d.nkx;
    cplx *l = q + (size_t)(i/half)*d.modes, a = l[k], b = l[o], c; c.x = (a.x + b.x)/2; c.y = (a.y - b.y)/2;
    l[k] = c; c.y = -c.y; if (k) l[o] = c;
}
// Per mode: heat flux, |q|^2/2, products of h with rate, streaming filter, -hyp q and -damp h, temperature times particle flux, product of h with q
enum { SUMS = 8 };
GPU sums(tables t, real damp, const double* wz, const cplx* q, const cplx* phi, const cplx* apar, const cplx* str, const cplx* dq, double* out)
{
    const dims& d = t.d; EACH((size_t)d.nz*d.modes); int z = i/d.modes, m = i%d.modes, j = m/d.nkx; double r[SUMS] = {0};
    for (int b = 0; b < d.nmu; b++) for (int a = 0; a < d.nv; a++) { int s = (z*d.nmu + b)*d.nv + a; size_t at = (size_t)s*d.modes + m;
        real x, x1, w = t.w[s], sf = t.sf[s]; cplx c = q[at], g = h_of(t, q, phi, apar, s, m), p = phi[i], o = apar[i], k = str[chained(t, i, b*d.nv + a)];
        if (j > 0) { NAME(gk_tube_flux)(c.x, c.y, p.x, p.y, o.x, o.y, t.v[a], t.vt, t.mu[b], t.bmag[z], t.ky[j], t.j0[(size_t)(z*d.nmu + b)*d.modes + m], w, t.fluxfac[z], &x, &x1); r[0] += x; r[6] += x1; }
        NAME(gk_tube_energy)(c.x, c.y, w, sf, &x); r[1] += x;
        NAME(gk_tube_product)(g.x, g.y, dq[at].x, dq[at].y, w, sf, &x); r[2] += x;
        NAME(gk_tube_product)(g.x, g.y, k.x, k.y, w, sf, &x); r[3] += x;
        NAME(gk_tube_product)(g.x, g.y, c.x, c.y, w, sf, &x); r[4] -= (double)x*t.hyp[m]; r[7] += x;
        NAME(gk_tube_product)(g.x, g.y, g.x, g.y, w, sf, &x); r[5] -= (double)x*damp*t.endw[i]; }
    double c = (j ? 2 : 1)*wz[z]; for (int e = 0; e < SUMS; e++) out[e*(size_t)d.nz*d.modes + i] = (e == 0 || e == 6 ? 1 : c)*r[e];
}
GPU products(tables t, const double* wz, const cplx* a, const cplx* b, double* out)
{
    const dims& d = t.d; EACH((size_t)d.nz*d.modes); int z = i/d.modes, m = i%d.modes; double r = 0;
    for (int e = 0; e < d.nmu*d.nv; e++) { int s = z*d.nmu*d.nv + e; size_t at = (size_t)s*d.modes + m; real x;
        NAME(gk_tube_product)(a[at].x, a[at].y, b[at].x, b[at].y, t.w[s], t.sf[s], &x); r += x; }
    out[i] = (m < d.nkx ? 1 : 2)*wz[z]*r;
}
template <class T> __global__ void sum_points(int modes, int nz, const double* a, double* out)
{ EACH(modes); double r = 0; for (int z = 0; z < nz; z++) r += a[(size_t)z*modes + i]; out[i] = r; }

struct lines { // transforms of n slabs
    int n = 0; cufftHandle x = 0, up = 0, down = 0; cplx *a = 0, *b = 0; real *ra = 0, *rb = 0;
};
enum { STATES = 9 };
struct solver {
    tables t; double *wz = 0, *work = 0, *mode_sums = 0; real *peaks = 0; real rate_lin, cfl, dt_max, damp_ends, kxmax, kymax; bool nonlinear, filter, coupled = false;
    double2 *mean = 0; cplx *n = 0, *phi = 0, *dphi = 0, *apar = 0, *dapar = 0, *chi = 0, *u = 0, *r = 0, *room = 0; cplx *x[STATES] = {0};
    lines tile, fields, points; std::vector<std::pair<cufftHandle, size_t>> chains; std::vector<void*> owned; size_t size;
    double dt = 1, full = 1, ends_step = 0; long bytes = 0; // full: step that sets the rate of the damping at the ends

    void set_step(double step, double limit) { dt = step; full = ends_step > 0 ? ends_step : limit; }
    template <class T> int make(T*& p, size_t n_) { void* q; int e = cudaMalloc(&q, n_*sizeof(T)); if (e) return e; owned.push_back(q); bytes += n_*sizeof(T); p = (T*)q; return 0; }
    template <class T, class S> int load(T*& p, const S* from, size_t n_)
    { std::vector<T> c(from, from + n_); TRY(make(p, n_)); TRY(cudaMemcpy(p, c.data(), n_*sizeof(T), cudaMemcpyHostToDevice)); return 0; }
    ~solver() { for (void* p : owned) cudaFree(p); for (auto& c : chains) cufftDestroy(c.first);
        for (lines* l : {&tile, &fields, &points, &second, &flutter}) for (cufftHandle p : {l->x, l->up, l->down}) if (p) cufftDestroy(p); }
    int lines_of(lines& l, int n_)
    {
        const dims& d = t.d; int one[1] = {d.nx}, line[1] = {d.ny}, gap = d.nx*n_; l.n = n_;
        TRY(cufftPlanMany(&l.x, 1, one, one, 1, d.nx, one, 1, d.nx, FFT_C2C, d.nky*n_));
        TRY(cufftPlanMany(&l.up, 1, line, line, gap, 1, line, gap, 1, FFT_C2R, gap));
        TRY(cufftPlanMany(&l.down, 1, line, line, gap, 1, line, gap, 1, FFT_R2C, gap));
        size_t half = (size_t)(d.ny/2 + 1)*gap, full = (size_t)d.ny*gap;
        TRY(make(l.a, half)); TRY(make(l.b, half)); TRY(make(l.ra, full)); TRY(make(l.rb, full)); return 0;
    }
    int to_grid(lines& l, const cplx* s)
    {
        const dims& d = t.d; spread<<<blocks((size_t)(d.ny/2 + 1)*l.n*d.nx, 256), 256>>>(t, l.n, s, l.a, l.b);
        TRY(execC2C(l.x, l.a, l.a, CUFFT_INVERSE)); TRY(execC2C(l.x, l.b, l.b, CUFFT_INVERSE));
        TRY(execC2R(l.up, l.a, l.ra)); TRY(execC2R(l.up, l.b, l.rb)); return 0;
    }
    int charges(int first, const cplx* q, cplx* n_, cplx* c)
    {
        size_t bytes = 4*t.d.nv*sizeof(real); int w = wide(t, bytes);
        charge<<<dim3(blocks(t.d.modes, w), t.d.nz), w*t.d.nv, w*bytes>>>(t, w, first, q, n_, c); return 0;
    }
    int field(const cplx* q, cplx* p) // apar stays zero. For a species whose fields others share the group sets both
    {
        if (coupled) return 0;
        int k = blocks((size_t)t.d.nz*t.d.modes, 128); TRY(charges(1, q, n, 0));
        zonal_mean<<<blocks(t.d.nkx, 128), 128>>>(t, n, mean); potential<<<k, 128>>>(t, n, mean, p); return 0;
    }
    int transform(cplx* a, int way) { for (auto& c : chains) TRY(execC2C(c.first, a + c.second, a + c.second, way)); return 0; }
    // r = streaming of a, or of h of a with its fields p and o, with its filter, in the order of the chains
    int stream(const cplx* a, const cplx* p, const cplx* o, real sign, real s, real f)
    {
        int k = blocks(size, 256), w = wide(t, t.d.nv*sizeof(cplx)), line = w*t.d.nv;
        gather<<<k, 256>>>(t, a, p, o, u); TRY(transform(u, CUFFT_FORWARD));
        waves<<<dim3(blocks(t.d.nz*t.d.modes, w), t.d.nmu), line, line*sizeof(cplx)>>>(t, w, sign, s, f, u, r); return transform(r, CUFFT_INVERSE);
    }
    size_t shared_bytes(bool all) { const dims& d = t.d; return (all ? d.nmu*d.nv*sizeof(cplx) : 0) + 6*(d.nv + 1)*sizeof(real); } // per mode
    int couple(int what, const cplx* q, const cplx* p, const cplx* o, cplx* out, cplx* back)
    {
        size_t bytes = shared_bytes(!room); int w = wide(t, bytes);
        velocity<<<dim3(blocks(t.d.modes, w), t.d.nz), w*t.d.nv, w*bytes>>>(t, w, what, (real)(damp_ends/full), q, p, o, r, out, back, room); return 0;
    }
    // out += sign {a, J0 (p - v_par o)}, or sign {a, b}/(zt sf) slab by slab
    int bracket(real sign, const cplx* a, const cplx* p, const cplx* o, const cplx* b, cplx* out)
    {
        const dims& d = t.d; int shared = 1, nb; const real *px, *py, *ax = 0, *ay = 0; real scale = sign*t.kxfac/((real)d.nx*d.ny);
        if (p) { chi_of<<<blocks((size_t)d.fields*d.modes, 256), 256>>>(t, p, chi); TRY(to_grid(fields, chi)); shared = d.nv; }
        if (p && coupled) { if (!flutter.n) TRY(lines_of(flutter, d.fields)); chi_of<<<blocks((size_t)d.fields*d.modes, 256), 256>>>(t, o, chi); TRY(to_grid(flutter, chi)); ax = flutter.ra; ay = flutter.rb; }
        for (int first = 0; first < d.slabs; first += tile.n) {
            TRY(to_grid(tile, a + (size_t)first*d.modes));
            if (!p) { if (!second.n) TRY(lines_of(second, tile.n)); TRY(to_grid(second, b + (size_t)first*d.modes)); px = second.ra; py = second.rb; nb = tile.n; }
            else { px = fields.ra; py = fields.rb; nb = d.fields; }
            product<<<blocks((size_t)d.ny*tile.n*d.nx, 256), 256>>>(t, tile.n, nb, p ? first : 0, shared, scale, tile.ra, tile.rb, px, py, ax, ay, tile.ra);
            TRY(execR2C(tile.down, tile.ra, tile.a)); TRY(execC2C(tile.x, tile.a, tile.a, CUFFT_FORWARD));
            collect<<<blocks((size_t)tile.n*d.modes, 256), 256>>>(t, tile.n, first, p == 0, tile.a, out + (size_t)first*d.modes);
        }
        return 0;
    }
    lines second, flutter;
    int linear(const cplx* q, const cplx* p, const cplx* o, cplx* out) { TRY(stream(q, p, o, 1, 1, filter)); return couple(RATE, q, p, o, out, 0); }
    // known: the fields of q are in phi and apar
    int rhs(const cplx* q, cplx* out, bool known = false)
    { if (!known) TRY(field(q, phi)); TRY(linear(q, phi, apar, out)); if (nonlinear) TRY(bracket(1, q, phi, apar, 0, out)); return 0; }
    int add(cplx* out, real c, const cplx* a, const cplx* b) { combine<<<blocks(size, 256), 256>>>(size, c, a, b, out); return 0; }
    // dpar: fprim, tprim, d ln d_perp, d ln nu_v, at q with its fields in phi and apar
    int parameter(const double* dpar, const cplx* q, cplx* out)
    {
        bool f = dpar[3] != 0 && filter; if (f) TRY(stream(q, 0, 0, 1, 0, 1));
        parameters<<<blocks(size, 256), 256>>>(t, (real)dpar[0], (real)dpar[1], (real)dpar[2], (real)dpar[3], q, phi, apar, f ? r : 0, out); return 0;
    }
    int jvp(const cplx* q, const cplx* dq, const double* dpar, cplx* out) // uses x[8]
    {
        TRY(field(dq, dphi)); TRY(linear(dq, dphi, dapar, out)); TRY(field(q, phi));
        if (nonlinear) { TRY(bracket(1, q, dphi, dapar, 0, out)); TRY(bracket(1, dq, phi, apar, 0, out)); }
        bool any = false; for (int e = 0; e < 4; e++) any = any || dpar[e] != 0;
        if (any) { TRY(parameter(dpar, q, x[8])); TRY(add(out, 1, out, x[8])); } return 0;
    }
    // Before the field equation, whose argument goes to x[8], and after it
    int vjp_terms(const cplx* q, const cplx* l, cplx* out, double* apar_)
    {
        TRY(field(q, phi));
        for (int e = 0; e < 4; e++) { double one[4] = {0, 0, 0, 0}, v; one[e] = 1; TRY(parameter(one, q, x[8])); TRY(product_of(l, x[8], &v)); apar_[e] += v; }
        TRY(stream(l, 0, 0, -1, 1, filter)); TRY(couple(ADJOINT, l, 0, 0, out, x[8]));
        if (nonlinear) { TRY(bracket(-1, l, phi, apar, 0, out)); TRY(bracket(1, l, 0, 0, q, x[8])); } return 0;
    }
    int vjp_total(cplx* out) { TRY(field(x[8], phi)); total<<<blocks(size, 256), 256>>>(t, out, phi, apar, out); return 0; }
    int product_of(const cplx* a, const cplx* b, double* v)
    { products<<<blocks((size_t)t.d.nz*t.d.modes, 128), 128>>>(t, wz, a, b, work); return collect_sum(1, v); }
    int collect_sum(int count, double* v) // sums over points and modes of count arrays in work
    {
        const dims& d = t.d; std::vector<double> c((size_t)count*d.modes);
        for (int e = 0; e < count; e++) sum_points<double><<<blocks(d.modes, 128), 128>>>(d.modes, d.nz, work + (size_t)e*d.nz*d.modes, mode_sums + (size_t)e*d.modes);
        TRY(cudaMemcpy(c.data(), mode_sums, c.size()*sizeof(double), cudaMemcpyDeviceToHost));
        for (int e = 0; e < count; e++) { v[e] = 0; for (int m = 0; m < d.modes; m++) v[e] += c[(size_t)e*d.modes + m]; } return 0;
    }
    // Largest stable step: linear bound plus E x B flow of phi, as gk_nl_dt
    int step_size(const cplx* q, double* dt_)
    {
        const dims& d = t.d; double top[2] = {0, 0}, vmax = 0; std::vector<real> v_(d.nv);
        TRY(field(q, phi));
        if (coupled) { TRY(cudaMemcpy(v_.data(), t.v, d.nv*sizeof(real), cudaMemcpyDeviceToHost)); for (real e : v_) vmax = fmax(vmax, (double)e*t.vt); }
        for (int part = 0; nonlinear && part < (coupled ? 2 : 1); part++) { TRY(to_grid(points, part ? apar : phi)); int n_ = d.nz*d.nx*d.ny, c = blocks(n_, 64); std::vector<real> v(2*c); double big[2] = {0, 0};
            largest<<<blocks(c, 256), 256>>>(n_, points.ra, peaks); largest<<<blocks(c, 256), 256>>>(n_, points.rb, peaks + c);
            TRY(cudaMemcpy(v.data(), peaks, v.size()*sizeof(real), cudaMemcpyDeviceToHost));
            for (int e = 0; e < 2*c; e++) big[e/c] = fmax(big[e/c], (double)v[e]); for (int e = 0; e < 2; e++) top[e] += (part ? vmax : 1)*big[e]; }
        *dt_ = fmin(dt_max, cfl*2.5/(rate_lin + fabs(t.kxfac)*(kxmax*top[1] + kymax*top[0]))); return 0;
    }
    // A stage of RK4 from the rate in x[2]: x[0] to the new state, x[1] next stage, x[3] sum
    void advance_stage(int e)
    {
        const real a[3] = {(real)(dt/2), (real)(dt/2), (real)dt}, b[4] = {(real)(dt/6), (real)(dt/3), (real)(dt/3), (real)(dt/6)};
        stage<<<blocks(size, 256), 256>>>(size, e == 0, e == 3, e < 3 ? a[e] : 0, b[e], x[0], x[2], x[3], x[1]);
        if (e == 3) { std::swap(x[0], x[3]); real_lines<<<blocks((size_t)t.d.slabs*((t.d.nkx + 1)/2), 256), 256>>>(t, x[0]); }
    }
    // after step_size, which leaves the fields of x[0]
    int step() { for (int e = 0; e < 4; e++) { TRY(rhs(e ? x[1] : x[0], x[2], e == 0)); advance_stage(e); } return 0; }
};
// Species with common fields, those of the first one
struct group {
    std::vector<solver*> s; real *den = 0, *skin = 0; cplx *n = 0, *c = 0; int magnetic = 0;
    int field(int from, cplx* p, cplx* a)
    {
        int points = s[0]->t.d.nz*s[0]->t.d.modes, k = blocks(points, 128);
        for (size_t e = 0; e < s.size(); e++) TRY(s[e]->charges(e == 0, s[e]->x[from], n, c));
        shared_fields<<<k, 128>>>(s[0]->t.d.modes, points, magnetic, den, skin, n, c, p, a); return 0;
    }
    int rhs(int from, int to, bool known = false) { if (!known) TRY(field(from, s[0]->phi, s[0]->apar)); for (solver* e : s) TRY(e->rhs(e->x[from], e->x[to])); return 0; }
};
} // namespace

// Status 0, or the code of CUDA or cuFFT. Arrays come in the order of Fortran and in double
extern "C" int NAME(gk_gpu_create)(const int* n, const double* p, const double* kx, const double* ky, const double* v, const double* mu,
    const double* bmag, const double* dbdz, const double* dv, const double* hvk, const double* v2_rest, const double* w, const double* sf, const double* j0,
    const double* den, const double* cvd, const double* gbd, const double* hyp, const double* endw, const double* wz, const double* fluxfac,
    const double* avgden, const double* lv, const double* ly, const double* j1, const double* k2, const double* vp, int nchain, const int* ch_n, const int* ch_j, const int* ch_i, void** handle)
{
    solver* s = new (std::nothrow) solver; *handle = s; if (!s) return cudaErrorMemoryAllocation;
    dims d; d.nx = n[0]; d.ny = n[1]; d.nv = n[2]; d.nmu = n[3]; d.nz = n[4]; d.nkx = n[5]; d.nky = n[6]; d.modes = d.nkx*d.nky; d.fields = d.nmu*d.nz; d.slabs = d.fields*d.nv;
    tables& t = s->t; t.d = d; s->nonlinear = n[7]; s->filter = n[8]; s->size = (size_t)d.slabs*d.modes; size_t points = (size_t)d.nz*d.modes;
    t.gradpar = p[0]; t.tau = p[1]; t.fprim = p[2]; t.tprim = p[3]; t.kxfac = p[4]; s->damp_ends = p[5]; s->cfl = p[6]; s->dt_max = p[7]; s->rate_lin = p[8]; t.nu = p[9]; t.vt = p[10]; t.zt = p[11]; t.source = p[12]; s->ends_step = p[13]; t.v2_hermite = n[10];
    s->kxmax = 0; s->kymax = 0; for (int i = 0; i < d.nkx; i++) s->kxmax = fmax(s->kxmax, kx[i]); for (int i = 0; i < d.nky; i++) s->kymax = fmax(s->kymax, ky[i]);
    TRY(s->load(t.kx, kx, d.nkx)); TRY(s->load(t.ky, ky, d.nky)); TRY(s->load(t.v, v, d.nv)); TRY(s->load(t.mu, mu, d.nmu)); TRY(s->load(t.bmag, bmag, d.nz));
    TRY(s->load(t.dbdz, dbdz, d.nz)); TRY(s->load(t.dv, dv, d.nv*d.nv)); TRY(s->load(t.hvk, hvk, d.nv*d.nv)); TRY(s->load(t.v2_rest, v2_rest, d.nv*d.nv)); TRY(s->load(t.w, w, d.slabs));
    // Large velocities underflow in single precision, and the sums and the adjoint divide by sf: 1/sf stays finite
    std::vector<double> floored(sf, sf + d.slabs); for (double& f : floored) f = fmax(f, (double)std::numeric_limits<real>::min());
    TRY(s->load(t.sf, floored.data(), d.slabs));
    TRY(s->load(t.j0, j0, (size_t)d.fields*d.modes)); TRY(s->load(t.den, den, points)); TRY(s->load(t.cvd, cvd, points)); TRY(s->load(t.gbd, gbd, points));
    TRY(s->load(t.hyp, hyp, d.modes)); TRY(s->load(t.endw, endw, points)); TRY(s->load(s->wz, wz, d.nz)); TRY(s->load(t.fluxfac, fluxfac, d.nz));
    TRY(s->load(t.lv, lv, d.nv*d.nv)); TRY(s->load(t.ly, ly, (size_t)d.nz*d.nmu*d.nmu)); TRY(s->load(t.vp, vp, d.fields)); TRY(s->load(t.k2, k2, points));
    TRY(s->load(t.j1, j1, (size_t)d.fields*d.modes)); if (s->shared_bytes(true) > SHARED) TRY(s->make(s->room, s->size));
    std::vector<double> zonal((size_t)d.nz*d.nkx, 0.0);
    for (int z = 0; z < d.nz; z++) for (int i = 1; i < d.nkx; i++) zonal[(size_t)z*d.nkx + i] = wz[z]/(den[(size_t)z*d.modes + i]*avgden[i]);
    TRY(s->load(t.zonal, zonal.data(), zonal.size()));
    // Chains by length. The mode k = 0 is no chain and gets lines of its own
    std::map<int, std::vector<std::vector<int>>> by; std::vector<int> stride(points), base(points), length(points), place(points), span(points); std::vector<double> wave(2*points);
    by[1].push_back({0});
    for (int c = 0; c < nchain; c++) { std::vector<int> l; for (int e = 0; e < ch_n[c]; e++) l.push_back((ch_j[c] - 1)*d.nkx + ch_i[(size_t)c*d.nkx + e] - 1); by[ch_n[c]].push_back(l); }
    size_t at = 0, c = 0; int nvel = d.nv*d.nmu;
    for (auto& b : by) { int links = b.first, len = links*d.nz, count = (int)b.second.size(), one[1] = {len}; cufftHandle plan;
        TRY(cufftPlanMany(&plan, 1, one, one, count*nvel, 1, one, count*nvel, 1, FFT_C2C, count*nvel)); s->chains.push_back({plan, at});
        for (int e = 0; e < len; e++) for (int l = 0; l < count; l++, c++) { if (c >= points) return -2;
            const std::vector<int>& modes = b.second[l]; size_t zm = (size_t)(e%d.nz)*d.modes + modes[e/d.nz];
            base[c] = place[zm] = (int)(at + (size_t)e*nvel*count + l); stride[c] = span[zm] = count; length[c] = len;
            double k = (e < len/2 + 1 ? e : e - len)/(double)links; wave[2*c] = modes[0] < d.nkx && 2*e == len && kx[modes[0]] < 0 ? -k : k; wave[2*c + 1] = fabs(k); }
        at += (size_t)len*nvel*count; }
    if (c != points) return -2;
    TRY(s->load(t.stride, stride.data(), points)); TRY(s->load(t.base, base.data(), points)); TRY(s->load(t.length, length.data(), points)); TRY(s->load(t.place, place.data(), points)); TRY(s->load(t.span, span.data(), points)); TRY(s->load(t.wave, wave.data(), 2*points));
    TRY(s->make(s->n, points)); TRY(s->make(s->mean, d.nkx)); TRY(s->make(s->phi, points)); TRY(s->make(s->dphi, points)); TRY(s->make(s->apar, points)); TRY(s->make(s->dapar, points));
    TRY(cudaMemset(s->apar, 0, points*sizeof(cplx))); TRY(cudaMemset(s->dapar, 0, points*sizeof(cplx))); TRY(s->make(s->work, SUMS*points)); TRY(s->make(s->mode_sums, SUMS*(size_t)d.modes));
    for (cplx** a : {&s->u, &s->r}) TRY(s->make(*a, s->size));
    for (int e = 0; e < STATES; e++) if (e < 4 || n[9]) TRY(s->make(s->x[e], s->size));
    if (s->nonlinear) { // tiles that stay in the cache of the card: up to 512 slabs of 192 x 64 points (benchmarks/gk-gpu)
        size_t most = (size_t)512*192*64/((size_t)d.nx*d.ny);
        int part = 1; for (int e = 2; e <= d.nz; e++) if (d.nz%e == 0 && (size_t)e*nvel <= most) part = e;
        TRY(s->make(s->chi, (size_t)d.fields*d.modes)); TRY(s->lines_of(s->tile, part*nvel)); TRY(s->lines_of(s->fields, d.fields)); TRY(s->lines_of(s->points, d.nz));
        TRY(s->make(s->peaks, 2*(size_t)blocks((size_t)d.nz*d.nx*d.ny, 64))); }
    return cudaGetLastError();
}
extern "C" void NAME(gk_gpu_destroy)(void* p) { delete (solver*)p; }
extern "C" double NAME(gk_gpu_bytes)(void* p) { return (double)((solver*)p)->bytes; }
extern "C" void NAME(gk_gpu_set_step)(void* p, double dt) { ((solver*)p)->set_step(dt, dt); }
// State e from and to the host, [z][mu][v][k_y][k_x]
extern "C" int NAME(gk_gpu_put)(void* p, int e, const double* q)
{ solver& s = *(solver*)p; std::vector<real> c(q, q + 2*s.size); return cudaMemcpy(s.x[e], c.data(), c.size()*sizeof(real), cudaMemcpyHostToDevice); }
extern "C" int NAME(gk_gpu_get)(void* p, int e, double* q)
{ solver& s = *(solver*)p; std::vector<real> c(2*s.size); TRY(cudaMemcpy(c.data(), s.x[e], c.size()*sizeof(real), cudaMemcpyDeviceToHost)); for (size_t i = 0; i < c.size(); i++) q[i] = c[i]; return 0; }
extern "C" int NAME(gk_gpu_rhs)(void* p, int from, int to) { solver& s = *(solver*)p; TRY(s.rhs(s.x[from], s.x[to])); return cudaGetLastError(); }
extern "C" int NAME(gk_gpu_jvp)(void* p, int q, int dq, int to, const double* dpar) { solver& s = *(solver*)p; TRY(s.jvp(s.x[q], s.x[dq], dpar, s.x[to])); return cudaGetLastError(); }
extern "C" int NAME(gk_gpu_vjp)(void* p, int q, int l, int to, double* apar) { solver& s = *(solver*)p; for (int e = 0; e < 4; e++) apar[e] = 0; TRY(s.vjp_terms(s.x[q], s.x[l], s.x[to], apar)); TRY(s.vjp_total(s.x[to])); return cudaGetLastError(); }
// Adaptive steps of state 0 from t to t_end, the last one shortened
extern "C" int NAME(gk_gpu_advance)(void* p, double* t, double t_end, int* steps, double* dt_cfl)
{
    solver& s = *(solver*)p; *steps = 0;
    while (*t < t_end - 1e-9) { TRY(s.step_size(s.x[0], dt_cfl)); if (!(*dt_cfl > 0)) return -3; s.set_step(fmin(*dt_cfl, t_end - *t), *dt_cfl); TRY(s.step()); *t += s.dt; (*steps)++; }
    return cudaGetLastError();
}
// Sums over all modes of state 0, flux per mode, and the potential [z][k_y][k_x]
extern "C" int NAME(gk_gpu_diagnose)(void* p, double* total, double* flux, double* phi)
{
    solver& s = *(solver*)p; const dims& d = s.t.d; size_t points = (size_t)d.nz*d.modes; if (!s.coupled) TRY(s.rhs(s.x[0], s.x[2]));
    sums<<<blocks(points, 128), 128>>>(s.t, (real)(s.damp_ends/s.full), s.wz, s.x[0], s.phi, s.apar, s.r, s.x[2], s.work); TRY(s.collect_sum(SUMS, total));
    TRY(cudaMemcpy(flux, s.mode_sums, d.modes*sizeof(double), cudaMemcpyDeviceToHost)); std::vector<real> c(2*points);
    total[SUMS] = 0; if (s.t.nu > 0) { TRY(s.couple(COLLIDE, s.x[0], s.phi, s.apar, s.x[3], 0)); ::total<<<blocks(s.size, 256), 256>>>(s.t, s.x[0], s.phi, s.apar, s.x[1]); TRY(s.product_of(s.x[1], s.x[3], total + SUMS)); }
    TRY(cudaMemcpy(c.data(), s.phi, c.size()*sizeof(real), cudaMemcpyDeviceToHost)); for (size_t i = 0; i < c.size(); i++) phi[i] = c[i]; return cudaGetLastError();
}
// ---- several species ----
// The solvers s share the fields of den and skin [z][k_y][k_x] (gk_tube_species.f90) from now on
extern "C" int NAME(gk_gpu_join)(int count, void** s, const double* den, const double* skin, int magnetic, void** handle)
{
    group* g = new (std::nothrow) group; *handle = g; if (!g) return cudaErrorMemoryAllocation; g->magnetic = magnetic;
    for (int e = 0; e < count; e++) g->s.push_back((solver*)s[e]); solver& a = *g->s[0]; size_t points = (size_t)a.t.d.nz*a.t.d.modes;
    TRY(a.load(g->den, den, points)); TRY(a.load(g->skin, skin, points)); TRY(a.make(g->c, points)); g->n = a.n;
    for (solver* b : g->s) { b->coupled = true; b->phi = a.phi; b->apar = a.apar; b->dphi = a.dphi; b->dapar = a.dapar; }
    return cudaGetLastError();
}
extern "C" void NAME(gk_gpu_part)(void* p) { delete (group*)p; }
extern "C" int NAME(gk_gpu_group_rhs)(void* p, int from, int to) { TRY(((group*)p)->rhs(from, to)); return cudaGetLastError(); }
// dpar, apar: [species][parameter]
extern "C" int NAME(gk_gpu_group_jvp)(void* p, int q, int dq, int to, const double* dpar)
{
    group& g = *(group*)p; solver& a = *g.s[0]; TRY(g.field(dq, a.dphi, a.dapar)); TRY(g.field(q, a.phi, a.apar));
    for (solver* s : g.s) { TRY(s->jvp(s->x[q], s->x[dq], dpar, s->x[to])); dpar += 4; } return cudaGetLastError();
}
extern "C" int NAME(gk_gpu_group_vjp)(void* p, int q, int l, int to, double* apar)
{
    group& g = *(group*)p; solver& a = *g.s[0]; TRY(g.field(q, a.phi, a.apar));
    for (solver* s : g.s) { for (int e = 0; e < 4; e++) apar[e] = 0; TRY(s->vjp_terms(s->x[q], s->x[l], s->x[to], apar)); apar += 4; }
    TRY(g.field(8, a.phi, a.apar)); for (solver* s : g.s) TRY(s->vjp_total(s->x[to])); return cudaGetLastError();
}
extern "C" int NAME(gk_gpu_group_advance)(void* p, double* t, double t_end, int* steps, double* dt_cfl)
{
    group& g = *(group*)p; solver& a = *g.s[0]; *steps = 0;
    while (*t < t_end - 1e-9) {
        TRY(g.field(0, a.phi, a.apar)); *dt_cfl = 1e300; for (solver* s : g.s) { double b; TRY(s->step_size(s->x[0], &b)); *dt_cfl = fmin(*dt_cfl, b); }
        if (!(*dt_cfl > 0)) return -3; double dt = fmin(*dt_cfl, t_end - *t); for (solver* s : g.s) s->set_step(dt, *dt_cfl);
        for (int e = 0; e < 4; e++) { TRY(g.rhs(e ? 1 : 0, 2, e == 0)); for (solver* s : g.s) s->advance_stage(e); } *t += dt; (*steps)++; }
    return cudaGetLastError();
}

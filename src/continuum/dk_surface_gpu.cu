// Linear algebra of surface_transport on one GPU (docs/drift-kinetics.md, "A surface on the GPU"):
// the bordered operator in double precision, block elimination in the Legendre degree with inverses
// of the Schur complements in precision T, and FGMRES for several right-hand sides at once.
// The physics enters as arrays of the host, no formula of the plasma stands here.
//
// Vectors of the host and of FGMRES: x(i, l, m, c), then mu(m), for point i of n = nt nz, degree l,
// speed node m and right-hand side c. Inside the elimination: z(i, c, m, l).
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

constexpr int panel = 64;

struct Failure { int code; };
void check(cudaError_t e) { if (e != cudaSuccess) throw Failure{100 + int(e)}; }
void check(cublasStatus_t e) { if (e != CUBLAS_STATUS_SUCCESS) throw Failure{2000 + int(e)}; }

template <class T> struct Array {
    T* p = nullptr;
    size_t size = 0;
    Array() = default;
    Array(const Array&) = delete;
    Array& operator=(const Array&) = delete;
    ~Array() { clear(); }
    void clear() { if (p) cudaFree(p); p = nullptr; size = 0; }
    void resize(size_t n) {
        if (n <= size) return;
        clear(); check(cudaMalloc(&p, n*sizeof(T))); size = n;
    }
    void put(const T* from, size_t n) { resize(n); check(cudaMemcpy(p, from, n*sizeof(T), cudaMemcpyHostToDevice)); }
};

void gemm(cublasHandle_t h, bool ta, bool tb, int m, int n, int k, double a, const double* A, int lda, long sa,
          const double* B, int ldb, long sb, double b, double* C, int ldc, long sc, int batch) {
    check(cublasDgemmStridedBatched(h, ta ? CUBLAS_OP_T : CUBLAS_OP_N, tb ? CUBLAS_OP_T : CUBLAS_OP_N, m, n, k, &a,
        A, lda, sa, B, ldb, sb, &b, C, ldc, sc, batch));
}
void gemm(cublasHandle_t h, bool ta, bool tb, int m, int n, int k, float a, const float* A, int lda, long sa,
          const float* B, int ldb, long sb, float b, float* C, int ldc, long sc, int batch) {
    check(cublasSgemmStridedBatched(h, ta ? CUBLAS_OP_T : CUBLAS_OP_N, tb ? CUBLAS_OP_T : CUBLAS_OP_N, m, n, k, &a,
        A, lda, sa, B, ldb, sb, &b, C, ldc, sc, batch));
}

// Row i of the surface derivative: nt entries along theta, nz along zeta. Transposed: column i.
struct Mesh {
    int nt, nz, n;
    const double *dt, *dz;      // dt(nt, nt), dz(nz, nz), column major
    const double *stream, *mirror, *advection;
    double drift_zeta;          // zeta part of the drift derivative over that of the parallel one
};
template <class T> struct Lines { const T *dt, *dz, *stream, *mirror; int nt, nz, n; };
template <class T> struct LineArrays {
    Array<T> part[4];
    void put(const double* const* a, int nt, int nz) {
        const size_t size[4] = {size_t(nt)*nt, size_t(nz)*nz, size_t(nt)*nz, size_t(nt)*nz};
        for (int k = 0; k < 4; ++k) { const std::vector<T> t(a[k], a[k] + size[k]); part[k].put(t.data(), size[k]); }
    }
    Lines<T> view(int nt, int nz) const { return {part[0].p, part[1].p, part[2].p, part[3].p, nt, nz, nt*nz}; }
};

// y = a (c1 stream D + c2 mirror) x + b y per column, or with the transposed matrix
template <class T, bool transposed>
__global__ void couple(Lines<T> g, int columns, T c1, T c2, T a, T b, const T* x, T* y) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x;
    if (e >= long(columns)*g.n) return;
    const int i = e % g.n, it = i % g.nt, iz = i/g.nt;
    const T* v = x + (e - i);
    T s = 0;
    if (transposed) {
        for (int j = 0; j < g.nt; ++j) s += g.dt[j + g.nt*it]*g.stream[j + g.nt*iz]*v[j + g.nt*iz];
        for (int j = 0; j < g.nz; ++j) s += g.dz[j + g.nz*iz]*g.stream[it + g.nt*j]*v[it + g.nt*j];
    } else {
        for (int j = 0; j < g.nt; ++j) s += g.dt[it + g.nt*j]*v[j + g.nt*iz];
        for (int j = 0; j < g.nz; ++j) s += g.dz[iz + g.nz*j]*v[it + g.nt*j];
        s *= g.stream[i];
    }
    s = a*(c1*s + c2*g.mirror[i]*v[i]);
    y[e] = b == T(0) ? s : s + b*y[e];
}

// y = x (c1 stream D + c2 mirror) for matrices of n rows
template <class T>
__global__ void couple_right(Lines<T> g, int batch, T c1, T c2, const T* x, T* y) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x;
    const long size = long(g.n)*g.n;
    if (e >= size*batch) return;
    const long f = e % size;
    const int i = f % g.n, j = f/g.n, jt = j % g.nt, jz = j/g.nt;
    const T* v = x + (e - f) + i;
    T s = 0;
    for (int k = 0; k < g.nt; ++k) s += v[long(g.n)*(k + g.nt*jz)]*g.stream[k + g.nt*jz]*g.dt[k + g.nt*jt];
    for (int k = 0; k < g.nz; ++k) s += v[long(g.n)*(jt + g.nt*k)]*g.stream[jt + g.nt*k]*g.dz[k + g.nz*jz];
    y[e] = c1*s + c2*v[long(g.n)*j]*g.mirror[j];
}

// Adds rate(m) I + omega(m) drift + shift(m) 1 w^T to the matrices m
template <class T>
__global__ void add_local(Mesh g, int batch, const double* rate, const double* omega, const double* shift,
                          const double* weight, T* a) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x, size = long(g.n)*g.n;
    if (e >= size*batch) return;
    const int m = e/size;
    const long f = e % size;
    const int i = f % g.n, j = f/g.n, it = i % g.nt, iz = i/g.nt, jt = j % g.nt, jz = j/g.nt;
    double s = i == j ? rate[m] : 0;
    if (shift) s += shift[m]*weight[j];
    if (omega) {
        double d = 0;
        if (iz == jz) d += g.dt[it + g.nt*jt];
        if (it == jt) d += g.drift_zeta*g.dz[iz + g.nz*jz];
        s += omega[m]*g.advection[i]*d;
    }
    a[e] += T(s);
}

// Gauss-Jordan inverses with partial pivoting of the diagonal blocks k..k+nb-1 of a into p(nb, nb, m).
// One thread per row, the work in double precision
template <class T>
__global__ void invert_block(int n, int k, int nb, const T* a, T* p, int* bad) {
    __shared__ double w[panel*panel];
    __shared__ int pivot[panel];
    __shared__ double scale;
    const int i = threadIdx.x, m = blockIdx.x;
    const T* s = a + long(n)*n*m + k + long(n)*k;
    if (i < nb) for (int j = 0; j < nb; ++j) w[i + nb*j] = s[i + long(n)*j];
    __syncthreads();
    for (int c = 0; c < nb; ++c) {
        if (i == 0) {
            int q = c;
            for (int r = c + 1; r < nb; ++r) if (fabs(w[r + nb*c]) > fabs(w[q + nb*c])) q = r;
            pivot[c] = q; scale = w[q + nb*c];
            if (!(fabs(scale) > 0)) *bad = 1;
        }
        __syncthreads();
        // swap rows, one thread per column
        if (i < nb && pivot[c] != c) {
            const double u = w[c + nb*i]; w[c + nb*i] = w[pivot[c] + nb*i]; w[pivot[c] + nb*i] = u;
        }
        __syncthreads();
        if (i < nb) w[c + nb*i] = (i == c ? 1.0 : w[c + nb*i])/scale;
        __syncthreads();
        if (i < nb && i != c) {
            const double u = w[i + nb*c];
            w[i + nb*c] = 0;
            for (int j = 0; j < nb; ++j) w[i + nb*j] -= u*w[c + nb*j];
        }
        __syncthreads();
    }
    for (int c = nb - 1; c >= 0; --c) {
        if (i < nb && pivot[c] != c) {
            const double u = w[i + nb*c]; w[i + nb*c] = w[i + nb*pivot[c]]; w[i + nb*pivot[c]] = u;
        }
        __syncthreads();
    }
    if (i < nb) for (int j = 0; j < nb; ++j) p[i + nb*j + long(nb)*nb*m] = w[i + nb*j];
}

// c = a(:, k:k+nb-1) minus the unit block, which replaces these columns in a
template <class T>
__global__ void take_columns(int n, int k, int nb, int batch, T* a, T* c) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x, size = long(n)*nb;
    if (e >= size*batch) return;
    const long m = e/size, f = e % size;
    const int i = f % n, j = f/n;
    T* at = a + long(n)*n*m + i + long(n)*(k + j);
    const T unit = i == k + j ? 1 : 0;
    c[e] = *at - unit; *at = unit;
}
template <class T>
__global__ void take_rows(int n, int k, int nb, int batch, const T* a, T* r) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x, size = long(n)*nb;
    if (e >= size*batch) return;
    const long m = e/size, f = e % size;
    r[e] = a[long(n)*n*m + k + f % nb + long(n)*(f/nb)];
}

// Coefficients of x(l - 1) and x(l + 1) in row l: streaming and mirror force
struct Degrees { const double *ls, *lm, *us, *um; };

// The bordered operator or its transpose but for the collisions, for all columns c
template <bool transposed>
__global__ void transport(Mesh g, Degrees d, int nl, int nm, int columns, const double* ratio, const double* electric,
                          const double* weight, const double* x, double* y) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x;
    const long body = long(g.n)*nl*nm, length = body + nm;
    if (e >= body*columns) return;
    const int c = e/body;
    const long f = e % body;
    const int i = f % g.n, l = (f/g.n) % nl, m = f/(long(g.n)*nl), it = i % g.nt, iz = i/g.nt;
    const double* v = x + length*c + (f - i);
    const double *below = v - g.n, *above = v + g.n;
    double bs = 0, as = 0, bm = 0, am = 0;
    if (transposed) {
        if (l > 0) { bs = d.us[l - 1]; bm = d.um[l - 1]; }
        if (l < nl - 1) { as = d.ls[l + 1]; am = d.lm[l + 1]; }
    } else {
        if (l > 0) { bs = d.ls[l]; bm = d.lm[l]; }
        if (l < nl - 1) { as = d.us[l]; am = d.um[l]; }
    }
    double s = 0, r = 0;
    auto line = [&](int j, double dt, double drift) {
        double u = 0;
        if (bs != 0) u += bs*below[j];
        if (as != 0) u += as*above[j];
        if (transposed) { s += dt*g.stream[j]*u; if (electric) r += drift*g.advection[j]*v[j]; }
        else { s += dt*u; if (electric) r += drift*v[j]; }
    };
    for (int j = 0; j < g.nt; ++j) {
        const double t = transposed ? g.dt[j + g.nt*it] : g.dt[it + g.nt*j];
        line(j + g.nt*iz, t, t);
    }
    for (int j = 0; j < g.nz; ++j) {
        const double t = transposed ? g.dz[j + g.nz*iz] : g.dz[iz + g.nz*j];
        line(it + g.nt*j, t, g.drift_zeta*t);
    }
    if (!transposed) { s *= g.stream[i]; r *= g.advection[i]; }
    double u = 0;
    if (l > 0) u += bm*below[i];
    if (l < nl - 1) u += am*above[i];
    s = ratio[m]*(s + g.mirror[i]*u);
    if (electric) s += electric[m]*r;
    if (l == 0) s += x[length*c + body + m]*(transposed ? weight[i] : 1.0);
    y[length*c + f] = s;
}

// Sum over the points of degree 0, with the weight or without
__global__ void border_rows(int n, int nl, int nm, int columns, const double* weight, const double* x, double* y) {
    const long body = long(n)*nl*nm, length = body + nm;
    const int e = blockIdx.x, c = e/nm, m = e % nm, i0 = threadIdx.x;
    __shared__ double part[256];
    double s = 0;
    for (int i = i0; i < n; i += blockDim.x) s += x[length*c + i + long(n)*nl*m]*(weight ? weight[i] : 1.0);
    part[i0] = s;
    for (int w = blockDim.x/2; w > 0; w /= 2) {
        __syncthreads();
        if (i0 < w) part[i0] += part[i0 + w];
    }
    if (i0 == 0) y[length*c + body + m] = part[0];
}

// z(i, c, m, l) = w(i, l, m, c) and back
template <class T>
__global__ void reorder(int n, int nl, int nm, int columns, bool back, double* w, T* z) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x, body = long(n)*nl*nm;
    if (e >= body*columns) return;
    const int c = e/body;
    const long f = e % body;
    const int i = f % n, l = (f/n) % nl, m = f/(long(n)*nl);
    T* at = z + i + long(n)*(c + long(columns)*(m + long(nm)*l));
    if (back) w[e] = *at; else *at = T(w[e]);
}

// w(i, l, m, c) = s(m) x(i, l, m, c), x with the border between the columns
__global__ void scale_speeds(int n, int nl, int nm, int columns, bool border, const double* s, const double* x, double* w) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x, body = long(n)*nl*nm;
    if (e >= body*columns) return;
    const int c = e/body;
    const long f = e % body;
    w[e] = (s ? s[f/(long(n)*nl)] : 1.0)*x[e + (border ? long(nm)*c : 0)];
}

// Degree 0 of the elimination: mu = (w . z - c)/(w . g) with z = S^-1 (r + shift c), x = z - mu g
template <class T>
__global__ void close_border(int n, int nm, int columns, const T* g, const double* weight, const double* wg,
                             const double* constraint, T* z, double* mu) {
    const int e = blockIdx.x, c = e % columns, m = e/columns, i0 = threadIdx.x;
    T* v = z + long(n)*e;
    const T* gv = g + long(n)*m;
    __shared__ double part[256];
    double s = 0;
    for (int i = i0; i < n; i += blockDim.x) s += (weight ? weight[i] : 1.0)*v[i];
    part[i0] = s;
    for (int w = blockDim.x/2; w > 0; w /= 2) {
        __syncthreads();
        if (i0 < w) part[i0] += part[i0 + w];
    }
    __syncthreads();
    const double u = (part[0] - constraint[m + nm*c])/wg[m];
    for (int i = i0; i < n; i += blockDim.x) v[i] = T(v[i] - u*gv[i]);
    if (i0 == 0) mu[m + nm*c] = u;
}
template <class T>
__global__ void add_border(int n, int nm, int columns, const double* shift, const double* constraint, const double* weight, T* z) {
    const long e = long(blockIdx.x)*blockDim.x + threadIdx.x;
    if (e >= long(n)*columns*nm) return;
    const int i = e % n, c = (e/n) % columns, m = e/(long(n)*columns);
    z[e] += T(shift[m]*constraint[m + nm*c]*(weight ? weight[i] : 1.0));
}

template <class T> __global__ void widen(size_t n, const float* x, T* y) {
    const size_t e = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (e < n) y[e] = T(x[e]);
}
__global__ void narrow(size_t n, const double* x, float* y) {
    const size_t e = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (e < n) y[e] = float(x[e]);
}

int blocks(size_t n, int per = 256) { return int((n + per - 1)/per); }

struct Solver {
    virtual ~Solver() = default;
    virtual void factor(int basis, const double* v, const double* inverse, const double* rate, const double* omega) = 0;
    virtual void solve(bool transposed, int columns, const double* rhs, double* x, double tolerance, int most,
                       int* iterations, double* residual, int* state) = 0;
};

// T: precision of the inverses in the sweeps, E: of the elimination that makes them
template <class T, class E> struct Transport : Solver {
    int nt, nz, n, nl, nm, nb;
    long body, length, square;
    bool drift;
    cublasHandle_t h{};
    cudaStream_t stream{}, copies{};
    cudaEvent_t idle{}, ready[2]{};
    Array<double> dt, dz, speed, mirror, advection, weight, coll, ratio, rinv, electric;
    Array<double> ls, lm, us, um;
    std::vector<double> c_ls, c_lm, c_us, c_um;
    LineArrays<T> sweep_lines;
    LineArrays<E> elimination_lines;
    Mesh g{};
    Lines<T> lines{};
    Lines<E> wide{};
    struct Basis {
        Array<double> v, inverse, shift, wg, wg_t;
        Array<T> g, g_t;
        std::vector<T*> block;      // inverses of degree l, n x n x nm
        std::vector<char> host;
    };
    std::vector<Basis> bases;
    // Inverses in the memory of the host pass through two buffers
    Array<T> stage[2];
    const T* staged[2] = {nullptr, nullptr};
    int next = 0;
    size_t reserve, most;      // free memory to keep, memory for the inverses
    size_t on_card = 0, on_host = 0;    // bytes of the inverses
    Array<double> w1, w2, mu1, mu2, residual_v, product, change, update;
    Array<T> z, tmp;

    Transport(const int* s, const double* const* a, double reserve_gb, double most_gb) {
        nt = s[0]; nz = s[1]; nl = s[2]; nm = s[3]; nb = s[4]; drift = s[5] != 0;
        n = nt*nz; body = long(n)*nl*nm; length = body + nm; square = long(n)*n;
        reserve = size_t(reserve_gb*1e9); most = most_gb > 0 ? size_t(most_gb*1e9) : ~size_t(0);
        check(cudaStreamCreate(&stream)); check(cudaStreamCreate(&copies)); check(cudaEventCreate(&idle));
        for (auto& e : ready) check(cudaEventCreate(&e));
        check(cublasCreate(&h)); check(cublasSetStream(h, stream));
        dt.put(a[0], nt*nt); dz.put(a[1], nz*nz); speed.put(a[2], n); mirror.put(a[3], n); weight.put(a[4], n);
        advection.put(a[5], n);
        c_ls.assign(a[6], a[6] + nl); c_lm.assign(a[7], a[7] + nl); c_us.assign(a[8], a[8] + nl); c_um.assign(a[9], a[9] + nl);
        ls.put(a[6], nl); lm.put(a[7], nl); us.put(a[8], nl); um.put(a[9], nl);
        coll.put(a[10], size_t(nm)*nm*nl); ratio.put(a[11], nm); electric.put(a[12], nm);
        std::vector<double> inv(nm);
        for (int m = 0; m < nm; ++m) inv[m] = 1/a[11][m];
        rinv.put(inv.data(), nm);
        g = {nt, nz, n, dt.p, dz.p, speed.p, mirror.p, advection.p, a[13][0]};
        sweep_lines.put(a, nt, nz); lines = sweep_lines.view(nt, nz);
        elimination_lines.put(a, nt, nz); wide = elimination_lines.view(nt, nz);
        bases = std::vector<Basis>(nb);
    }
    ~Transport() override {
        cudaStreamSynchronize(stream); cudaStreamSynchronize(copies);
        for (auto& b : bases) for (size_t l = 0; l < b.block.size(); ++l) {
            if (b.host[l]) cudaFreeHost(b.block[l]); else cudaFree(b.block[l]);
        }
        for (auto e : ready) cudaEventDestroy(e);
        cudaEventDestroy(idle); cublasDestroy(h); cudaStreamDestroy(copies); cudaStreamDestroy(stream);
    }

    // a <- a^-1 for nm matrices
    void invert(E* a, E* rows, E* p, E* c, E* r, int* bad) {
        for (int k = 0; k < n; k += panel) {
            const int w = std::min(panel, n - k);
            invert_block<E><<<nm, panel, 0, stream>>>(n, k, w, a, p, bad);
            take_columns<E><<<blocks(size_t(n)*w*nm), 256, 0, stream>>>(n, k, w, nm, a, c);
            take_rows<E><<<blocks(size_t(n)*w*nm), 256, 0, stream>>>(n, k, w, nm, a, rows);
            gemm(h, false, false, w, n, w, E(1), p, w, long(w)*w, rows, w, long(w)*n, E(0), r, w, long(w)*n, nm);
            gemm(h, false, false, n, n, w, E(-1), c, n, long(n)*w, r, w, long(w)*n, E(1), a, n, square, nm);
        }
    }

    void factor(int basis, const double* v, const double* inverse, const double* rate, const double* omega) override {
        Basis& b = bases[basis];
        staged[0] = staged[1] = nullptr;
        b.v.put(v, nm*nm); b.inverse.put(inverse, nm*nm);
        const size_t one = size_t(square)*nm;
        Array<E> work, other, rows, p, c, r;
        work.resize(one); other.resize(one);
        rows.resize(size_t(n)*panel*nm); c.resize(size_t(n)*panel*nm); r.resize(size_t(n)*panel*nm);
        p.resize(size_t(panel)*panel*nm);
        Array<T> narrowed;
        Array<int> bad; bad.resize(1); check(cudaMemset(bad.p, 0, sizeof(int)));
        Array<double> rates, omegas;
        rates.put(rate, size_t(nl)*nm);     // rate(m, l)
        if (drift) omegas.put(omega, nm);
        b.block.assign(nl, nullptr); b.host.assign(nl, 0);
        b.shift.resize(nm);
        const int all = blocks(one);
        for (int l = nl - 1; l >= 0; --l) {
            E* s = work.p;
            check(cudaMemsetAsync(s, 0, one*sizeof(E), stream));
            if (l < nl - 1) {
                // other still holds the inverse of degree l + 1
                couple_right<E><<<all, 256, 0, stream>>>(wide, nm, E(c_ls[l + 1]), E(c_lm[l + 1]), other.p, s);
                couple<E, false><<<all, 256, 0, stream>>>(wide, n*nm, E(c_us[l]), E(c_um[l]), E(-1), E(0), s, other.p);
                std::swap(work.p, other.p);
                s = work.p;
            }
            if (l == 0) {
                // One eigenvalue of degree 0 vanishes without electric field. 1 w^T moves it, the border
                // takes the change back.
                std::vector<double> shift(nm);
                std::vector<E> diagonal(n);
                for (int m = 0; m < nm; ++m) {
                    check(cudaStreamSynchronize(stream));
                    check(cudaMemcpy2D(diagonal.data(), sizeof(E), s + square*m, (n + 1)*sizeof(E), sizeof(E), n, cudaMemcpyDeviceToHost));
                    for (E d : diagonal) shift[m] += std::fabs(double(d))/n;
                }
                b.shift.put(shift.data(), nm);
            }
            add_local<E><<<all, 256, 0, stream>>>(g, nm, rates.p + long(nm)*l, drift ? omegas.p : nullptr,
                l == 0 ? b.shift.p : nullptr, weight.p, s);
            invert(s, rows.p, p.p, c.p, r.p, bad.p);
            size_t free_ = 0, total = 0;
            check(cudaMemGetInfo(&free_, &total));
            T* keep = nullptr;
            if (free_ > reserve + one*sizeof(T) && on_card + one*sizeof(T) <= most) {
                check(cudaMalloc(&keep, one*sizeof(T)));
                on_card += one*sizeof(T);
            } else {
                check(cudaHostAlloc(reinterpret_cast<void**>(&keep), one*sizeof(T), cudaHostAllocDefault));
                b.host[l] = 1; on_host += one*sizeof(T);
            }
            if (sizeof(T) == sizeof(E)) check(cudaMemcpyAsync(keep, s, one*sizeof(T), cudaMemcpyDefault, stream));
            else {
                narrowed.resize(one);
                narrow<<<all, 256, 0, stream>>>(one, reinterpret_cast<double*>(s), reinterpret_cast<float*>(narrowed.p));
                check(cudaMemcpyAsync(keep, narrowed.p, one*sizeof(T), cudaMemcpyDefault, stream));
            }
            b.block[l] = keep;
            std::swap(work.p, other.p);
        }
        check(cudaStreamSynchronize(stream));
        int failed = 0;
        check(cudaMemcpy(&failed, bad.p, sizeof(int), cudaMemcpyDeviceToHost));
        if (failed) throw Failure{1};
        // g = S_0^-1 1 and S_0^-T w with their means, for the border
        Array<double> one_v;
        for (int t = 0; t < 2; ++t) {
            std::vector<double> unit(n, 1.0);
            one_v.put(unit.data(), n);
            const double* from = t ? weight.p : one_v.p;
            Array<E> source; source.resize(size_t(n)*nm);
            std::vector<double> at(n);
            check(cudaMemcpy(at.data(), from, n*sizeof(double), cudaMemcpyDeviceToHost));
            std::vector<E> many(size_t(n)*nm);
            for (int m = 0; m < nm; ++m) for (int i = 0; i < n; ++i) many[i + size_t(n)*m] = at[i];
            source.put(many.data(), many.size());
            Array<E> gv; gv.resize(size_t(n)*nm);
            gemm(h, t == 1, false, n, 1, n, E(1), other.p, n, square, source.p, n, n, E(0), gv.p, n, n, nm);
            check(cudaStreamSynchronize(stream));
            check(cudaMemcpy(many.data(), gv.p, many.size()*sizeof(E), cudaMemcpyDeviceToHost));
            const std::vector<T> rounded(many.begin(), many.end());
            (t ? b.g_t : b.g).put(rounded.data(), rounded.size());
            const double* to = t ? one_v.p : weight.p;
            check(cudaMemcpy(at.data(), to, n*sizeof(double), cudaMemcpyDeviceToHost));
            std::vector<double> mean(nm);
            for (int m = 0; m < nm; ++m) {
                double s = 0;
                for (int i = 0; i < n; ++i) s += at[i]*many[i + size_t(n)*m];
                mean[m] = s;
                if (!(std::fabs(s) > 0)) throw Failure{1};
            }
            (t ? b.wg_t : b.wg).put(mean.data(), nm);
        }
    }

    // The inverse of degree l on the card. after: the degree that the sweep needs next, copied ahead
    const T* fetch(Basis& b, int l, int after) {
        const T* found = b.block[l];
        // Everything that used the buffers is in the stream by now
        check(cudaEventRecord(idle, stream));
        if (b.host[l]) {
            int s = staged[0] == found ? 0 : staged[1] == found ? 1 : -1;
            if (s < 0) { s = next; load(s, found); }
            check(cudaStreamWaitEvent(stream, ready[s], 0));
            next = 1 - s;
            found = stage[s].p;
        }
        if (after >= 0 && after < nl && b.host[after] && staged[0] != b.block[after] && staged[1] != b.block[after])
            load(next, b.block[after]);
        return found;
    }
    void load(int s, const T* from) {
        const size_t one = size_t(square)*nm;
        stage[s].resize(one);
        check(cudaStreamWaitEvent(copies, idle, 0));
        check(cudaMemcpyAsync(stage[s].p, from, one*sizeof(T), cudaMemcpyHostToDevice, copies));
        check(cudaEventRecord(ready[s], copies));
        staged[s] = from;
    }

    // z <- bordered block elimination of z(i, c, m, l), constraint and mu of (m, c)
    void sweep(Basis& b, bool t, int columns, const double* constraint, double* mu) {
        const long level = long(n)*columns*nm;
        const int count = columns*nm, all = blocks(level);
        tmp.resize(level);
        auto couple_to = [&](int l, bool above, T a, T beta, const T* x, T* y) {
            // entry (l, l + 1) or (l, l - 1) of the matrix or of its transpose
            T c1, c2;
            if (above) { c1 = T(t ? c_ls[l + 1] : c_us[l]); c2 = T(t ? c_lm[l + 1] : c_um[l]); }
            else { c1 = T(t ? c_us[l - 1] : c_ls[l]); c2 = T(t ? c_um[l - 1] : c_lm[l]); }
            if (t) couple<T, true><<<all, 256, 0, stream>>>(lines, count, c1, c2, a, beta, x, y);
            else couple<T, false><<<all, 256, 0, stream>>>(lines, count, c1, c2, a, beta, x, y);
        };
        for (int l = nl - 1; l >= 0; --l) {
            T* zl = z.p + level*l;
            if (l < nl - 1) couple_to(l, true, T(-1), T(1), z.p + level*(l + 1), zl);
            if (l == 0) add_border<T><<<all, 256, 0, stream>>>(n, nm, columns, b.shift.p, constraint, t ? weight.p : nullptr, zl);
            const T* s = fetch(b, l, l > 0 ? l - 1 : 1);
            gemm(h, t, false, n, columns, n, T(1), s, n, square, zl, n, long(n)*columns, T(0), tmp.p, n, long(n)*columns, nm);
            check(cudaMemcpyAsync(zl, tmp.p, level*sizeof(T), cudaMemcpyDeviceToDevice, stream));
        }
        close_border<T><<<count, 256, 0, stream>>>(n, nm, columns, t ? b.g_t.p : b.g.p, t ? nullptr : weight.p,
            t ? b.wg_t.p : b.wg.p, constraint, z.p, mu);
        for (int l = 1; l < nl; ++l) {
            T* zl = z.p + level*l;
            couple_to(l, false, T(1), T(0), zl - level, tmp.p);
            const T* s = fetch(b, l, l + 1 < nl ? l + 1 : -1);
            gemm(h, t, false, n, columns, n, T(-1), s, n, square, tmp.p, n, long(n)*columns, T(1), zl, n, long(n)*columns, nm);
        }
    }

    void speeds(bool right_transposed, const double* x, int ldx, const double* matrix, double* y, int ldy, int rows) {
        gemm(h, false, right_transposed, rows, nm, nm, 1.0, x, ldx, 0, matrix, nm, 0, 0.0, y, ldy, 0, 1);
    }

    void basis_solve(Basis& b, bool t, int columns, const double* in, double* out) {
        const int all = blocks(body*columns), rows = n*nl;
        w1.resize(body*columns); w2.resize(body*columns); mu1.resize(size_t(nm)*columns); mu2.resize(size_t(nm)*columns);
        z.resize(body*columns);
        scale_speeds<<<all, 256, 0, stream>>>(n, nl, nm, columns, true, t ? nullptr : rinv.p, in, w1.p);
        for (int c = 0; c < columns; ++c) {
            speeds(!t, w1.p + body*c, rows, t ? b.v.p : b.inverse.p, w2.p + body*c, rows, rows);
            const double* border = in + length*c + body;
            if (t) {
                scale_speeds<<<1, 256, 0, stream>>>(1, 1, nm, 1, false, ratio.p, border, mu2.p + long(nm)*c);
                gemm(h, true, false, nm, 1, nm, 1.0, b.v.p, nm, 0, mu2.p + long(nm)*c, nm, 0, 0.0, mu1.p + long(nm)*c, nm, 0, 1);
            } else gemm(h, false, false, nm, 1, nm, 1.0, b.inverse.p, nm, 0, border, nm, 0, 0.0, mu1.p + long(nm)*c, nm, 0, 1);
        }
        reorder<T><<<all, 256, 0, stream>>>(n, nl, nm, columns, false, w2.p, z.p);
        sweep(b, t, columns, mu1.p, mu2.p);
        reorder<T><<<all, 256, 0, stream>>>(n, nl, nm, columns, true, w2.p, z.p);
        for (int c = 0; c < columns; ++c) {
            double* o = out + length*c;
            speeds(!t, w2.p + body*c, rows, t ? b.inverse.p : b.v.p, o, rows, rows);
            if (t) scale_speeds<<<blocks(body), 256, 0, stream>>>(n, nl, nm, 1, false, rinv.p, o, o);
            gemm(h, t, false, nm, 1, nm, 1.0, t ? b.inverse.p : b.v.p, nm, 0, mu2.p + long(nm)*c, nm, 0, 0.0,
                mu1.p + long(nm)*c, nm, 0, 1);
            scale_speeds<<<1, 256, 0, stream>>>(1, 1, nm, 1, false, t ? nullptr : ratio.p, mu1.p + long(nm)*c, o + body);
        }
    }

    void apply(bool t, int columns, const double* x, double* y) {
        const Degrees d{ls.p, lm.p, us.p, um.p};
        const int all = blocks(body*columns);
        if (t) transport<true><<<all, 256, 0, stream>>>(g, d, nl, nm, columns, ratio.p, drift ? electric.p : nullptr, weight.p, x, y);
        else transport<false><<<all, 256, 0, stream>>>(g, d, nl, nm, columns, ratio.p, drift ? electric.p : nullptr, weight.p, x, y);
        for (int c = 0; c < columns; ++c)
            gemm(h, false, !t, n, nm, nm, -1.0, x + length*c, n*nl, n, coll.p, nm, long(nm)*nm, 1.0, y + length*c, n*nl, n, nl);
        border_rows<<<nm*columns, 256, 0, stream>>>(n, nl, nm, columns, t ? nullptr : weight.p, x, y);
    }

    void precondition(bool t, int columns, const double* in, double* out) {
        const size_t size = size_t(length)*columns;
        for (int j = 0; j < nb; ++j) {
            Basis& b = bases[t ? nb - 1 - j : j];
            if (j == 0) { basis_solve(b, t, columns, in, out); continue; }
            product.resize(size); change.resize(size);
            apply(t, columns, out, product.p);
            const double minus = -1, plus = 1;
            check(cublasDscal(h, int(size), &minus, product.p, 1));
            check(cublasDaxpy(h, int(size), &plus, in, 1, product.p, 1));
            basis_solve(b, t, columns, product.p, change.p);
            check(cublasDaxpy(h, int(size), &plus, change.p, 1, out, 1));
        }
    }

    // FGMRES of every column with its own Krylov space and common applications of the matrices.
    // The residual that decides is computed from the solution in double precision.
    void solve(bool t, int columns, const double* rhs, double* x, double tolerance, int most,
               int* iterations, double* residual, int* state) override {
        const size_t size = size_t(length)*columns;
        const int nc = columns, N = int(length);
        update.resize(size); residual_v.resize(size); product.resize(size); change.resize(size);
        w1.resize(body*nc); w2.resize(body*nc); z.resize(body*nc); tmp.resize(long(n)*nc*nm);
        Array<double> b, u;
        b.put(rhs, size); u.resize(size);
        check(cudaMemset(u.p, 0, size*sizeof(double)));
        if (on_host > 0) for (auto& s : stage) s.resize(size_t(square)*nm);
        size_t free_ = 0, total = 0;
        check(cudaMemGetInfo(&free_, &total));
        const size_t vector = size*(sizeof(double) + sizeof(float));
        const int longest = int(std::min<size_t>(std::min(most, 800), (free_ > (512u << 20) ? free_ - (512u << 20) : 0)/vector));
        if (longest < 2*16) throw Failure{2};
        std::vector<std::vector<double>> hess(nc), cs(nc), sn(nc), e1(nc);
        std::vector<double> scale(nc), beta(nc);
        std::vector<char> active(nc);
        // Blocks of Krylov vectors, allocated when the iteration reaches them
        constexpr int chunk = 16;
        std::vector<double*> V; std::vector<float*> Z;
        auto clean = [&] { for (auto p : V) cudaFree(p); for (auto p : Z) cudaFree(p); };
        Array<double> coefficients;
        coefficients.resize(longest + chunk + 2);
        auto v_at = [&](int j, int c) { return V[j/chunk] + size*(j % chunk) + length*c; };
        auto z_at = [&](int j, int c) { return Z[j/chunk] + size*(j % chunk) + length*c; };
        auto ready = [&](int j) {
            while (int(V.size())*chunk <= j) {
                double* p = nullptr; float* q = nullptr;
                check(cudaMalloc(&p, size*chunk*sizeof(double))); V.push_back(p);
                check(cudaMalloc(&q, size*chunk*sizeof(float))); Z.push_back(q);
            }
        };
        try {
            const double minus = -1, plus = 1, zero = 0;
            for (int c = 0; c < nc; ++c) {
                check(cublasDnrm2(h, N, b.p + length*c, 1, &scale[c]));
                state[c] = 0; iterations[c] = 0; residual[c] = 0;
            }
            int done = 0;
            double last = 1e300;
            bool lost = false;
            while (true) {
                apply(t, nc, u.p, residual_v.p);
                check(cublasDscal(h, int(size), &minus, residual_v.p, 1));
                check(cublasDaxpy(h, int(size), &plus, b.p, 1, residual_v.p, 1));
                bool any = false; double worst = 0;
                for (int c = 0; c < nc; ++c) {
                    check(cublasDnrm2(h, N, residual_v.p + length*c, 1, &beta[c]));
                    residual[c] = scale[c] > 0 ? beta[c]/scale[c] : 0;
                    // Not a number counts as failed
                    active[c] = !(residual[c] <= tolerance);
                    any = any || active[c]; worst = std::max(worst, residual[c]);
                    if (!std::isfinite(residual[c])) lost = true;
                }
                if (!any) break;
                if (lost || done >= most || !(worst < 0.5*last)) {
                    for (int c = 0; c < nc; ++c) if (active[c]) state[c] = 1;
                    break;
                }
                last = worst;
                const int m = std::min(longest - chunk, most - done);
                ready(0);
                for (int c = 0; c < nc; ++c) {
                    hess[c].assign(size_t(m + 1)*m, 0.0); cs[c].assign(m, 0.0); sn[c].assign(m, 0.0); e1[c].assign(m + 1, 0.0);
                    e1[c][0] = beta[c];
                    const double f = beta[c] > 0 ? 1/beta[c] : 0;
                    check(cudaMemcpyAsync(v_at(0, c), residual_v.p + length*c, length*sizeof(double), cudaMemcpyDeviceToDevice, stream));
                    check(cublasDscal(h, N, &f, v_at(0, c), 1));
                }
                std::vector<int> used(nc, 0);
                int k = 0;
                for (; k < m; ++k) {
                    bool more = false;
                    for (int c = 0; c < nc; ++c) more = more || active[c];
                    if (!more) break;
                    // Inverses without a correct digit: the caller repeats the elimination in double precision
                    if (sizeof(E) == 4 && k == 50) {
                        double best = 1;
                        for (int c = 0; c < nc; ++c) if (active[c]) best = std::min(best, std::fabs(e1[c][k])/scale[c]);
                        if (best > 0.5) { lost = true; break; }
                    }
                    ready(k + 1);
                    precondition(t, nc, v_at(k, 0), update.p);
                    narrow<<<blocks(size), 256, 0, stream>>>(size, update.p, z_at(k, 0));
                    // The operator acts on the vector that is kept
                    widen<double><<<blocks(size), 256, 0, stream>>>(size, z_at(k, 0), update.p);
                    apply(t, nc, update.p, v_at(k + 1, 0));
                    for (int c = 0; c < nc; ++c) {
                        double* w = v_at(k + 1, c);
                        if (!active[c]) { check(cudaMemsetAsync(w, 0, length*sizeof(double), stream)); continue; }
                        std::vector<double> column(k + 2, 0.0), part(k + 1);
                        for (int pass = 0; pass < 2; ++pass) for (int q = 0; q <= k/chunk; ++q) {
                            const int count = std::min(chunk, k + 1 - q*chunk);
                            check(cublasDgemv(h, CUBLAS_OP_T, N, count, &plus, v_at(q*chunk, c), int(size), w, 1, &zero, coefficients.p, 1));
                            check(cublasDgemv(h, CUBLAS_OP_N, N, count, &minus, v_at(q*chunk, c), int(size), coefficients.p, 1, &plus, w, 1));
                            check(cudaMemcpyAsync(part.data(), coefficients.p, count*sizeof(double), cudaMemcpyDeviceToHost, stream));
                            check(cudaStreamSynchronize(stream));
                            for (int i = 0; i < count; ++i) column[q*chunk + i] += part[i];
                        }
                        double norm;
                        check(cublasDnrm2(h, N, w, 1, &norm));
                        column[k + 1] = norm;
                        const double f = norm > 0 ? 1/norm : 0;
                        check(cublasDscal(h, N, &f, w, 1));
                        for (int i = 0; i < k; ++i) {
                            const double a = column[i], d = column[i + 1];
                            column[i] = cs[c][i]*a + sn[c][i]*d; column[i + 1] = -sn[c][i]*a + cs[c][i]*d;
                        }
                        const double r = std::hypot(column[k], column[k + 1]);
                        if (!(r > 0)) { active[c] = 0; continue; }
                        cs[c][k] = column[k]/r; sn[c][k] = column[k + 1]/r;
                        column[k] = r;
                        e1[c][k + 1] = -sn[c][k]*e1[c][k]; e1[c][k] *= cs[c][k];
                        for (int i = 0; i <= k; ++i) hess[c][i + size_t(m + 1)*k] = column[i];
                        used[c] = k + 1;
                        // Slightly below the tolerance, for the residual is computed anew
                        if (std::fabs(e1[c][k + 1]) <= 0.9*tolerance*scale[c]) active[c] = 0;
                    }
                }
                for (int c = 0; c < nc; ++c) {
                    const int kc = used[c];
                    iterations[c] += kc;
                    std::vector<double> y(kc);
                    for (int i = kc - 1; i >= 0; --i) {
                        double s = e1[c][i];
                        for (int j = i + 1; j < kc; ++j) s -= hess[c][i + size_t(m + 1)*j]*y[j];
                        y[i] = s/hess[c][i + size_t(m + 1)*i];
                    }
                    for (int j = 0; j < kc; ++j) {
                        widen<double><<<blocks(length), 256, 0, stream>>>(size_t(length), z_at(j, c), update.p);
                        check(cublasDaxpy(h, N, &y[j], update.p, 1, u.p + length*c, 1));
                    }
                }
                done += k;
            }
            check(cudaStreamSynchronize(stream));
            check(cudaMemcpy(x, u.p, size*sizeof(double), cudaMemcpyDeviceToHost));
        } catch (...) { cudaStreamSynchronize(stream); clean(); throw; }
        clean();
    }
};

template <class F> int guarded(F f) {
    try { f(); return 0; } catch (const Failure& e) { return e.code; } catch (...) { return 3; }
}
}  // namespace

extern "C" {
// sizes: nt, nz, degrees, speed nodes, bases, drift. Precision of the inverses and of the elimination: 32 or 64
int dk_gpu_create(const int* sizes, const double* const* arrays, int bits, int elimination, double reserve, double most,
                  void** handle) {
    *handle = nullptr;
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || devices < 1) return -1;
    return guarded([&]() -> void {
        if (bits == 64) *handle = static_cast<Solver*>(new Transport<double, double>(sizes, arrays, reserve, most));
        else if (elimination == 64) *handle = static_cast<Solver*>(new Transport<float, double>(sizes, arrays, reserve, most));
        else *handle = static_cast<Solver*>(new Transport<float, float>(sizes, arrays, reserve, most));
    });
}
int dk_gpu_factor(void* handle, int basis, const double* v, const double* inverse, const double* rate, const double* omega) {
    return guarded([&] { static_cast<Solver*>(handle)->factor(basis, v, inverse, rate, omega); });
}
int dk_gpu_solve(void* handle, int transposed, int columns, const double* rhs, double* x, double tolerance, int most,
                 int* iterations, double* residual, int* state) {
    return guarded([&] {
        static_cast<Solver*>(handle)->solve(transposed != 0, columns, rhs, x, tolerance, most, iterations, residual, state);
    });
}
void dk_gpu_destroy(void* handle) { delete static_cast<Solver*>(handle); }
}

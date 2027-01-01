// Time and error of the E x B bracket N = d_x g d_y p - d_y g d_x p of a flux tube on one GPU
// (README.md). Spectra are f(x, y) = sum f(kx, ky) exp(i kx x + i ky y) on the modes kept by the
// 2/3 rule, k_y >= 0, in single precision. A slab is one pair (z, mu) or (z, mu, v) in (x, y).
//   full:   two-dimensional cuFFT of every slab
//   pruned: lines in x for the kept k_y alone, then lines in y. With the order (x, slab, k_y) the
//           lines of all slabs of a tile form one plan, and a tile stays in the cache of the card
// usage: bracket NX NY SLABS FIELDS TILE REPEATS. The potential of slab s is that of s % FIELDS
#include <cufft.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <chrono>
#include <complex>
#include <vector>
#include "bracket_point.cuh"

typedef cufftComplex c32;
#define CHECK(call) do { int e_ = (int)(call); if (e_) { \
    fprintf(stderr, "%s:%d error %d\n", __FILE__, __LINE__, e_); exit(1); } } while (0)

struct grid { int nx, ny, mx, my; }; // kept: |kx| <= mx, 0 <= ky <= my
static __device__ c32 times_i(float k, c32 a) { c32 r; r.x = -k*a.y; r.y = k*a.x; return r; }

// Kept spectrum s[slab][ky][ikx + mx] to padded derivative spectra. gap: distance of k_y lines,
// pitch: of slabs, so both orders use the same kernel
__global__ void spread(grid g, int n, const c32* s, c32* dx, c32* dy, int gap, int pitch)
{
    int t = blockIdx.y, j = blockIdx.x, i = blockDim.x*blockIdx.z + threadIdx.x;
    if (i >= g.nx) return;
    int k = i <= g.nx/2 ? i : i - g.nx;
    c32 a = {0, 0}, b = {0, 0};
    if (abs(k) <= g.mx) {
        c32 v = s[((size_t)t*(g.my + 1) + j)*(2*g.mx + 1) + k + g.mx];
        a = times_i((float)k, v); b = times_i((float)j, v);
    }
    size_t at = (size_t)j*gap + (size_t)t*pitch + i;
    dx[at] = a; dy[at] = b;
}
__global__ void zero(c32* a, size_t n) // lines k_y > my
{
    size_t i = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
    if (i < n) a[i].x = a[i].y = 0;
}
// Pointwise product on the grid, from fortgen. Slab s uses the potential first + s % fields
__global__ void product(size_t slab, int n, int fields, int offset, int tiled, int ny, int nx,
    const float* gx, const float* gy, const float* px, const float* py, float scale, float* out)
{
    size_t i = (size_t)blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= slab*n) return;
    size_t p;
    if (tiled) { // (x, slab, y)
        size_t row = i/nx, x = i%nx; int s = (int)(row%n); size_t y = row/n;
        p = ((size_t)((s + offset)%fields)*ny + y)*nx + x;
    } else p = (size_t)((i/slab + offset)%fields)*slab + i%slab;
    bracket_point(gx[i], gy[i], px[p], py[p], scale, &out[i]);
}
__global__ void gather(grid g, int n, const c32* f, c32* s, int gap, int pitch)
{
    int t = blockIdx.y, j = blockIdx.x, i = blockDim.x*blockIdx.z + threadIdx.x;
    if (i > 2*g.mx) return;
    int k = i - g.mx;
    s[((size_t)t*(g.my + 1) + j)*(2*g.mx + 1) + i] = f[(size_t)j*gap + (size_t)t*pitch + (k < 0 ? k + g.nx : k)];
}
static void spread_all(grid g, int n, const c32* s, c32* dx, c32* dy, int gap, int pitch)
{ spread<<<dim3(g.my + 1, n, (g.nx + 191)/192), 192>>>(g, n, s, dx, dy, gap, pitch); }
static void gather_all(grid g, int n, const c32* f, c32* s, int gap, int pitch)
{ gather<<<dim3(g.my + 1, n, (2*g.mx + 192)/192), 192>>>(g, n, f, s, gap, pitch); }
static void zero_all(c32* a, size_t n) { zero<<<(unsigned)((n + 255)/256), 256>>>(a, n); }
static void multiply(size_t slab, int n, int fields, int offset, int tiled, grid g, const float* gx,
    const float* gy, const float* px, const float* py, float* out)
{
    product<<<(unsigned)((slab*n + 255)/256), 256>>>(slab, n, fields, offset, tiled, g.ny, g.nx, gx, gy, px, py,
        1.0f/(g.nx*(float)g.ny), out);
}
template <class T> T* device(size_t n) { void* p; CHECK(cudaMalloc(&p, n*sizeof(T))); return (T*)p; }

// Plans of n slabs for one route. Out of place, the complex to real transform overwrites its input
struct route {
    grid g; int n, pruned, gap, pitch; cufftHandle x = 0, up = 0, down = 0;
    c32 *a, *b; float *ra, *rb;
    void make(grid g_, int n_, int pruned_)
    {
        g = g_; n = n_; pruned = pruned_; int half = g.ny/2 + 1, two[2] = {g.ny, g.nx};
        if (pruned) {
            gap = g.nx*n; pitch = g.nx;
            int one[1] = {g.nx}, line[1] = {g.ny};
            CHECK(cufftPlanMany(&x, 1, one, one, 1, g.nx, one, 1, g.nx, CUFFT_C2C, (g.my + 1)*n));
            CHECK(cufftPlanMany(&up, 1, line, line, gap, 1, line, gap, 1, CUFFT_C2R, gap));
            CHECK(cufftPlanMany(&down, 1, line, line, gap, 1, line, gap, 1, CUFFT_R2C, gap));
        } else { // half spectrum in the last index: y along it, x across
            two[0] = g.nx; two[1] = g.ny; gap = 1; pitch = half*g.nx;
            CHECK(cufftPlanMany(&up, 2, two, NULL, 1, 0, NULL, 1, 0, CUFFT_C2R, n));
            CHECK(cufftPlanMany(&down, 2, two, NULL, 1, 0, NULL, 1, 0, CUFFT_R2C, n));
        }
        a = device<c32>((size_t)half*g.nx*n); b = device<c32>((size_t)half*g.nx*n);
        ra = device<float>((size_t)g.ny*g.nx*n); rb = device<float>((size_t)g.ny*g.nx*n);
    }
    void to_grid(const c32* s, float* dx, float* dy);
    void from_grid(float* r, c32* s);
    size_t work() { size_t w = 0, s; for (cufftHandle p : {x, up, down}) if (p) { CHECK(cufftGetSize(p, &s)); w += s; } return w; }
};
// Order of the full transform: [kx][ky]
__global__ void spread2(grid g, int n, const c32* s, c32* dx, c32* dy)
{
    int t = blockIdx.y, i = blockIdx.x, j = threadIdx.x, half = g.ny/2 + 1;
    if (j >= half) return;
    int k = i <= g.nx/2 ? i : i - g.nx;
    c32 a = {0, 0}, b = {0, 0};
    if (abs(k) <= g.mx && j <= g.my) {
        c32 v = s[((size_t)t*(g.my + 1) + j)*(2*g.mx + 1) + k + g.mx];
        a = times_i((float)k, v); b = times_i((float)j, v);
    }
    size_t at = ((size_t)t*g.nx + i)*half + j;
    dx[at] = a; dy[at] = b;
}
__global__ void gather2(grid g, int n, const c32* f, c32* s)
{
    int t = blockIdx.y, i = blockIdx.x, j = threadIdx.x, half = g.ny/2 + 1, k = i - g.mx;
    if (j > g.my) return;
    s[((size_t)t*(g.my + 1) + j)*(2*g.mx + 1) + i] = f[((size_t)t*g.nx + (k < 0 ? k + g.nx : k))*half + j];
}
void route::to_grid(const c32* s, float* dx, float* dy)
{
    if (pruned) {
        spread_all(g, n, s, a, b, gap, pitch);
        size_t kept = (size_t)(g.my + 1)*gap, rest = (size_t)(g.ny/2 - g.my)*gap;
        zero_all(a + kept, rest); zero_all(b + kept, rest);
        CHECK(cufftExecC2C(x, a, a, CUFFT_INVERSE)); CHECK(cufftExecC2C(x, b, b, CUFFT_INVERSE));
    } else spread2<<<dim3(g.nx, n), 256>>>(g, n, s, a, b);
    CHECK(cufftExecC2R(up, a, dx)); CHECK(cufftExecC2R(up, b, dy));
}
void route::from_grid(float* r, c32* s)
{
    CHECK(cufftExecR2C(down, r, a));
    if (pruned) {
        CHECK(cufftExecC2C(x, a, a, CUFFT_FORWARD));
        gather_all(g, n, a, s, gap, pitch);
    } else gather2<<<dim3(2*g.mx + 1, n), 256>>>(g, n, a, s);
}

__global__ void reorder_kernel(grid g, int n, const float* in, float* out)
{
    int t = blockIdx.y, j = blockIdx.x, i = threadIdx.x + blockDim.x*blockIdx.z;
    if (i < g.nx) out[((size_t)t*g.ny + j)*g.nx + i] = in[((size_t)j*n + t)*g.nx + i];
}
void reorder(grid g, int n, const float* in, float* out)
{ reorder_kernel<<<dim3(g.ny, n, (g.nx + 191)/192), 192>>>(g, n, in, out); }

int main(int argc, char** argv)
{
    if (argc < 7) { fprintf(stderr, "usage: bracket NX NY SLABS FIELDS TILE REPEATS\n"); return 1; }
    grid g; g.nx = atoi(argv[1]); g.ny = atoi(argv[2]); g.mx = (g.nx - 1)/3; g.my = (g.ny - 1)/3;
    int slabs = atoi(argv[3]), fields = atoi(argv[4]), tile = atoi(argv[5]), repeats = atoi(argv[6]);
    if (slabs % tile) { fprintf(stderr, "TILE has to divide SLABS\n"); return 1; }
    if (g.ny/2 + 1 > 256) { fprintf(stderr, "NY up to 510\n"); return 1; }
    size_t modes = (size_t)(2*g.mx + 1)*(g.my + 1), real_slab = (size_t)g.nx*g.ny;
    std::vector<c32> host(modes*slabs), pot(modes*fields), result(modes*slabs);
    srand(7);
    auto fill = [&](std::vector<c32>& v, int n) { for (int t = 0; t < n; t++) for (int j = 0; j <= g.my; j++)
        for (int i = -g.mx; i <= g.mx; i++) {
            float fall = 1.0f/(1 + 0.1f*(i*i + j*j));
            c32 z; z.x = fall*(rand()/(float)RAND_MAX - 0.5f); z.y = fall*(rand()/(float)RAND_MAX - 0.5f);
            v[(t*(size_t)(g.my + 1) + j)*(2*g.mx + 1) + i + g.mx] = z; } };
    fill(host, slabs); fill(pot, fields);
    auto real_line = [&](std::vector<c32>& v, int n) { // f(-kx, 0) = conj f(kx, 0)
        for (int t = 0; t < n; t++) { c32* l = &v[t*modes + g.mx]; l[0].x = l[0].y = 0;
            for (int i = 1; i <= g.mx; i++) { l[-i].x = l[i].x; l[-i].y = -l[i].y; } } };
    real_line(host, slabs); real_line(pot, fields);
    c32 *s = device<c32>(modes*slabs), *p = device<c32>(modes*fields), *out = device<c32>(modes*slabs);
    CHECK(cudaMemcpy(s, host.data(), modes*slabs*sizeof(c32), cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(p, pot.data(), modes*fields*sizeof(c32), cudaMemcpyHostToDevice));
    // Direct sum in double precision for the first and the last slab
    typedef std::complex<double> c64;
    auto at = [&](const c32* v, int i, int j) -> c64 { bool flip = j < 0; if (flip) { i = -i; j = -j; }
        if (abs(i) > g.mx || j > g.my) return 0;
        c32 z = v[(size_t)j*(2*g.mx + 1) + i + g.mx]; return c64(z.x, flip ? -z.y : z.y); };
    std::vector<c64> exact(2*modes);
    for (int q = 0; q < 2; q++) { const c32 *gs = &host[q*(slabs - 1)*modes], *ps = &pot[(q*(slabs - 1)%fields)*modes];
        #pragma omp parallel for schedule(dynamic)
        for (int j = 0; j <= g.my; j++) for (int i = -g.mx; i <= g.mx; i++) { c64 sum = 0;
            for (int b = -g.my; b <= g.my; b++) for (int a = -g.mx; a <= g.mx; a++)
                sum += (double)(b*i - a*j)*at(gs, i - a, j - b)*at(ps, a, b)*(-1.0);
            exact[(q*(size_t)(g.my + 1) + j)*(2*g.mx + 1) + i + g.mx] = sum; } }
    cudaDeviceProp prop; CHECK(cudaGetDeviceProperties(&prop, 0));
    printf("card,route,nx,ny,slabs,fields,tile,ms,ns_per_point,work_MiB,rms_error\n");
    for (int pruned = 0; pruned < 2; pruned++) {
        route r, f; int n = tile; r.make(g, n, pruned); f.make(g, fields, pruned);
        // The potentials stay on the grid in the order [field][y or x][...] of one slab each
        float *px = device<float>(real_slab*fields), *py = device<float>(real_slab*fields);
        double best = 1e30;
        for (int it = 0; it < repeats + 2; it++) {
            CHECK(cudaDeviceSynchronize());
            auto t0 = std::chrono::steady_clock::now();
            if (pruned) { // (x, field, y) to (x, y, field)
                f.to_grid(p, f.ra, f.rb);
                reorder(g, fields, f.ra, px); reorder(g, fields, f.rb, py);
            } else f.to_grid(p, px, py);
            for (int first = 0; first < slabs; first += n) {
                r.to_grid(s + first*modes, r.ra, r.rb);
                multiply(real_slab, n, fields, first%fields, pruned, g, r.ra, r.rb, px, py, r.ra);
                r.from_grid(r.ra, out + first*modes);
            }
            CHECK(cudaDeviceSynchronize());
            CHECK(cudaGetLastError()); // a kernel that did not start leaves zeros and a good time
            double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (it > 1 && ms < best) best = ms;
        }
        CHECK(cudaMemcpy(result.data(), out, modes*slabs*sizeof(c32), cudaMemcpyDeviceToHost));
        double diff = 0, norm = 0;
        for (int q = 0; q < 2; q++) for (size_t i = 0; i < modes; i++) {
            c32 z = result[q*(slabs - 1)*modes + i]; c64 e = exact[q*modes + i];
            diff += std::norm(c64(z.x, z.y) - e); norm += std::norm(e); }
        printf("%s,%s,%d,%d,%d,%d,%d,%.3f,%.4f,%.0f,%.2e\n", prop.name, pruned ? "pruned" : "full", g.nx, g.ny,
            slabs, fields, tile, best, best*1e6/((double)real_slab*slabs), (r.work() + f.work())/1048576.0, sqrt(diff/norm));
        for (void* q : {(void*)r.a, (void*)r.b, (void*)r.ra, (void*)r.rb, (void*)f.a, (void*)f.b, (void*)f.ra, (void*)f.rb, (void*)px, (void*)py}) cudaFree(q);
        for (cufftHandle h : {r.x, r.up, r.down, f.x, f.up, f.down}) if (h) cufftDestroy(h);
    }
}

// Time and error of the implicit step of particles along the line on one GPU (README.md),
//   h + tau v dh/dl = r,   v = +-u(l),                                                     (1)
// exact for r linear in time between two points: h_2 = E h_1 + w_1 r_1 + w_2 r_2, a = dl/(tau u),
// E = exp(-a), w_2 = 1 - (1 - E)/a, w_1 = (1 - E)/a - E. Passing orbits run through the links of a
// chain of modes, trapped ones return at the ends of their well. One pass finds the value at the
// end for h = 0 at the start, the closure follows, a second pass writes h.
// Test: h = exp(i kappa l) in both directions on rings of three links, r from (1).
// usage: orbit_sweep MODES POINTS ORBITS TAU REPEATS, MODES a multiple of 3
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <chrono>
#include <vector>
#include "orbit_leg.cuh"

#define CHECK(call) do { int e_ = (int)(call); if (e_) { \
    fprintf(stderr, "%s:%d error %d\n", __FILE__, __LINE__, e_); exit(1); } } while (0)
struct leg { float decay, first, second; };
struct shape { int modes, points, orbits, trapped; }; // trapped orbits come first

static __device__ __forceinline__ float2 step(float2 h, leg c, float2 a, float2 b)
{
    float2 r;
    orbit_leg(h.x, c.decay, c.first, c.second, a.x, b.x, &r.x);
    orbit_leg(h.y, c.decay, c.first, c.second, a.y, b.y, &r.y);
    return r;
}
// Arrays [direction][orbit][z][mode], legs [orbit][z] between z and z + 1. well[2 v], well[2 v + 1]:
// first and last point. Passing orbits end at the first point of the next link, that is at z = points
template <bool write> __global__ void sweep(shape s, const leg* legs, const int* well, const float2* r,
    const int* link, float2* start, float2* h)
{
    int v = blockIdx.y, m = blockIdx.x*blockDim.x + threadIdx.x;
    if (m >= s.modes) return;
    bool held = v < s.trapped;
    int lo = well[2*v], hi = well[2*v + 1];
    size_t plane = (size_t)s.modes*s.points, back = plane*s.orbits;
    const float2 *up = r + v*plane + m, *down = up + back;
    float2 *hup = h + v*plane + m, *hdown = hup + back;
    float2 *s_up = start + (size_t)v*s.modes + m, *s_down = s_up + (size_t)s.orbits*s.modes;
    float2 now = {0, 0}; if (write) now = *s_up;
    float2 a = up[(size_t)lo*s.modes];
    if (write) hup[(size_t)lo*s.modes] = now;
    for (int z = lo; z < hi; z++) {
        float2 b = z + 1 < s.points ? up[(size_t)(z + 1)*s.modes] : r[v*plane + link[m]];
        now = step(now, legs[v*(size_t)s.points + z], a, b); a = b;
        if (write && z + 1 < s.points) hup[(size_t)(z + 1)*s.modes] = now;
    }
    if (!held) { if (!write) *s_up = now; now.x = now.y = 0; if (write) now = *s_down; }
    a = held ? down[(size_t)hi*s.modes] : r[back + v*plane + link[m]];
    if (write && held) hdown[(size_t)hi*s.modes] = now;
    for (int z = hi - 1; z >= lo; z--) {
        float2 b = down[(size_t)z*s.modes];
        now = step(now, legs[v*(size_t)s.points + z], a, b); a = b;
        if (write) hdown[(size_t)z*s.modes] = now;
    }
    if (!write) *(held ? s_up : s_down) = now;
}
// Values at the start from those at the end. Chains are consecutive modes [3 c, 3 c + 3) here
__global__ void close(shape s, const float* round, float2* start)
{
    int v = blockIdx.y, c = blockIdx.x*blockDim.x + threadIdx.x;
    if (3*c >= s.modes) return;
    float p = round[v];
    float2* up = start + (size_t)v*s.modes + 3*c; float2* down = up + (size_t)s.orbits*s.modes;
    if (v < s.trapped) { // 1/(1 - p) = round
        for (int j = 0; j < 3; j++) { up[j].x *= p; up[j].y *= p; }
        return;
    }
    float ring = 1/(1 - p*p*p); // through the three links
    float2 e[3] = {up[0], up[1], up[2]}, d[3] = {down[0], down[1], down[2]};
    for (int j = 0; j < 3; j++) {
        int a = (j + 2)%3, b = (j + 1)%3; // the links before and the one before that
        up[j].x = ring*(e[a].x + p*(e[b].x + p*e[j].x)); up[j].y = ring*(e[a].y + p*(e[b].y + p*e[j].y));
        down[j].x = ring*(d[b].x + p*(d[a].x + p*d[j].x)); down[j].y = ring*(d[b].y + p*(d[a].y + p*d[j].y));
    }
}
int main(int argc, char** argv)
{
    if (argc < 6) { fprintf(stderr, "usage: orbit_sweep MODES POINTS ORBITS TAU REPEATS\n"); return 1; }
    shape s; s.modes = atoi(argv[1])/3*3; s.points = atoi(argv[2]); s.orbits = atoi(argv[3]); s.trapped = s.orbits/2;
    double tau = atof(argv[4]); int repeats = atoi(argv[5]);
    size_t plane = (size_t)s.modes*s.points, all = 2*plane*s.orbits;
    double length = 2*acos(-1.0), dl = length/s.points;
    auto speed = [&](int v, double l) { return (0.3 + v%8)*(1 + 0.2*cos(l)); };
    std::vector<leg> legs((size_t)s.orbits*s.points); std::vector<int> well(2*s.orbits), link(s.modes);
    std::vector<float> round(s.orbits); std::vector<float2> r(all), h(all);
    for (int m = 0; m < s.modes; m++) link[m] = m%3 == 2 ? m - 2 : m + 1;
    for (int v = 0; v < s.orbits; v++) {
        bool held = v < s.trapped; int cut = s.points/8*(1 + v%3);
        well[2*v] = held ? cut : 0; well[2*v + 1] = held ? s.points - cut : s.points;
        double sum = 0;
        for (int z = 0; z < s.points; z++) {
            double a = dl/(tau*speed(v, (z + 0.5)*dl)), e = exp(-a), mean = -expm1(-a)/a;
            legs[v*(size_t)s.points + z] = {(float)e, (float)(mean - e), (float)(1 - mean)};
            if (z >= well[2*v] && z < well[2*v + 1]) sum += a;
        }
        round[v] = held ? (float)(-1/expm1(-2*sum)) : (float)exp(-sum);
    }
    // kappa = n/3 is periodic on the ring, the phase of a link follows from its place
    auto kappa = [&](int m) { return (1 + m/3%5)/3.0; };
    #pragma omp parallel for
    for (int v = 0; v < s.orbits; v++) for (int z = 0; z < s.points; z++) for (int m = 0; m < s.modes; m++) {
        double k = kappa(m), phase = k*(z*dl + m%3*length), c = k*tau*speed(v, z*dl);
        size_t at = ((size_t)v*s.points + z)*s.modes + m;
        r[at] = {(float)(cos(phase) - c*sin(phase)), (float)(sin(phase) + c*cos(phase))};
        r[at + all/2] = {(float)(cos(phase) + c*sin(phase)), (float)(sin(phase) - c*cos(phase))};
    }
    auto put = [&](const void* a, size_t n) { void* p; CHECK(cudaMalloc(&p, n)); CHECK(cudaMemcpy(p, a, n, cudaMemcpyHostToDevice)); return p; };
    leg* dl_ = (leg*)put(legs.data(), legs.size()*sizeof(leg)); int* dw = (int*)put(well.data(), well.size()*4);
    int* dk = (int*)put(link.data(), link.size()*4); float* dq = (float*)put(round.data(), round.size()*4);
    float2* dr = (float2*)put(r.data(), all*8); float2 *dh, *ds;
    CHECK(cudaMalloc(&dh, all*8)); CHECK(cudaMalloc(&ds, (size_t)2*s.orbits*s.modes*8)); CHECK(cudaMemset(dh, 0, all*8));
    dim3 blocks((s.modes + 127)/128, s.orbits); double best = 1e30;
    for (int it = 0; it < repeats + 2; it++) {
        CHECK(cudaDeviceSynchronize()); auto t0 = std::chrono::steady_clock::now();
        sweep<false><<<blocks, 128>>>(s, dl_, dw, dr, dk, ds, dh);
        close<<<dim3((s.modes/3 + 127)/128, s.orbits), 128>>>(s, dq, ds);
        sweep<true><<<blocks, 128>>>(s, dl_, dw, dr, dk, ds, dh);
        CHECK(cudaDeviceSynchronize()); CHECK(cudaGetLastError());
        double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (it > 1 && ms < best) best = ms;
    }
    CHECK(cudaMemcpy(h.data(), dh, all*8, cudaMemcpyDeviceToHost));
    double error[2] = {0, 0}, norm[2] = {0, 0};
    for (int v = 0; v < s.orbits; v++) for (int z = well[2*v]; z <= well[2*v + 1] && z < s.points; z++) for (int m = 0; m < s.modes; m++) {
        double phase = kappa(m)*(z*dl + m%3*length); int held = v < s.trapped; size_t at = ((size_t)v*s.points + z)*s.modes + m;
        for (size_t side : {(size_t)0, all/2}) { float2 g = h[at + side];
            error[held] += pow(g.x - cos(phase), 2) + pow(g.y - sin(phase), 2); norm[held] += 1; } }
    cudaDeviceProp prop; CHECK(cudaGetDeviceProperties(&prop, 0));
    printf("card,modes,points,orbits,tau,ms,ns_per_value,error_passing,error_trapped\n");
    printf("%s,%d,%d,%d,%g,%.3f,%.4f,%.2e,%.2e\n", prop.name, s.modes, s.points, s.orbits, tau, best, best*1e6/all,
        sqrt(error[0]/norm[0]), sqrt(error[1]/norm[1]));
}

/* Seed of drand48 from ASCOT5_SEED. ascot5_main 5.6.4 always takes 0, so that the pieces of a run that is
 * split over processes share their random numbers (README.md).
 * cc -O1 -shared -fPIC -o seed.so ascot5_seed.c; ASCOT5_SEED=7 LD_PRELOAD=$PWD/seed.so ascot5_main --in=piece7 */
#include <stdint.h>
#include <stdlib.h>
void srand48(long seed) {
    const char *s = getenv("ASCOT5_SEED");
    uint64_t z = 0;
    unsigned short x[3] = {0x330e, seed & 0xffff, (seed >> 16) & 0xffff};
    if (s) {
        for (; *s >= '0' && *s <= '9'; s++) z = 10 * z + (uint64_t)(*s - '0');
        /* splitmix64, as neighbouring seeds of drand48 give a lattice */
        z = (z + 1) * 0x9e3779b97f4a7c15u;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
        z ^= z >> 31;
        x[0] = z; x[1] = z >> 16; x[2] = z >> 32;
    }
    seed48(x);
}

/* Entry points of dk_surface_gpu.cu in a build without MILCA_ENABLE_CUDA: every one reports status -1. */
int dk_gpu_create(void) { return -1; }
int dk_gpu_factor(void) { return -1; }
int dk_gpu_solve(void) { return -1; }
void dk_gpu_destroy(void) {}

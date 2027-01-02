/* Entry points of boozer_mc_gpu.cu in a build without MILCA_ENABLE_CUDA: every one reports status -1. */
int boozer_gpu_create(void) { return -1; }
void boozer_gpu_destroy(void) {}
int boozer_gpu_run(void) { return -1; }
int boozer_gpu_symplectic(void) { return -1; }
int boozer_gpu_jvp(void) { return -1; }
int boozer_gpu_vjp(void) { return -1; }

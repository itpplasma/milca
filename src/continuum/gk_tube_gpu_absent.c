/* Entry points of gk_tube_gpu.cu in a build without MILCA_ENABLE_CUDA: every one reports status -1. */
#define ABSENT(name) int name##_f32(void) { return -1; } int name##_f64(void) { return -1; }
ABSENT(gk_gpu_create) ABSENT(gk_gpu_put) ABSENT(gk_gpu_get) ABSENT(gk_gpu_rhs) ABSENT(gk_gpu_jvp) ABSENT(gk_gpu_vjp)
ABSENT(gk_gpu_advance) ABSENT(gk_gpu_diagnose)
ABSENT(gk_gpu_join) ABSENT(gk_gpu_group_rhs) ABSENT(gk_gpu_group_jvp) ABSENT(gk_gpu_group_vjp) ABSENT(gk_gpu_group_advance)
void gk_gpu_part_f32(void) {}
void gk_gpu_part_f64(void) {}
void gk_gpu_destroy_f32(void) {}
void gk_gpu_destroy_f64(void) {}
void gk_gpu_set_step_f32(void) {}
void gk_gpu_set_step_f64(void) {}
double gk_gpu_bytes_f32(void) { return 0; }
double gk_gpu_bytes_f64(void) { return 0; }

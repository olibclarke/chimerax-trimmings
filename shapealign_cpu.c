/* Optional Apple Silicon worker kernel. The sum and FMA order matches
 * ChimeraX's trilinear interpolator for the native float32 working grid.
 * Each gradient occupies one SIMD vector, including an unused fourth lane.
 */
#include <arm_neon.h>

typedef float32x4_t Vec;

void shape_differences(const float *v, Vec *g, int nx, int ny, int nz) {
    const int plane = nx*ny;
    for (int i = plane; i < plane*(nz-1); ++i) {
        g[i] = (Vec){v[i+1]-v[i-1], v[i+nx]-v[i-nx], v[i+plane]-v[i-plane], 0};
    }
}

static inline Vec transform(Vec a, Vec b, Vec c, Vec p) {
    return vfmaq_laneq_f32(vfmaq_laneq_f32(vmulq_laneq_f32(b,p,1),a,p,0),c,p,2);
}

void shape_gradients(const Vec *g, int nx, int ny, int nz, const double *m,
                     const float *points, int n, float *out) {
    const int plane = nx*ny;
    const Vec a = {m[0],m[4],m[8],0}, b = {m[1],m[5],m[9],0}, c = {m[2],m[6],m[10],0};
    const Vec offset = {m[3],m[7],m[11],1}, limit = {nx-2,ny-2,nz-2,2};
    const Vec r0 = {m[0],m[1],m[2],0}, r1 = {m[4],m[5],m[6],0}, r2 = {m[8],m[9],m[10],0};
    for (int i = 0; i < n; ++i, points += 3, out += 3) {
        Vec p = transform(a,b,c,(Vec){points[0],points[1],points[2],0}) + offset;
        /* All eight corners must have both neighbours along every axis. */
        if (!vminvq_u32(vandq_u32(vcgeq_f32(p,vdupq_n_f32(1)),vcltq_f32(p,limit)))) {
            out[0] = out[1] = out[2] = 0;
            continue;
        }
        int32x4_t k = vcvtq_s32_f32(p);
        const Vec *q = g + k[0] + k[1]*nx + k[2]*plane;
        Vec t = p - vcvtq_f32_s32(k), u = 1.f-t;
        Vec acc = vdupq_n_f32(0);
        float w = .5f*u[0]*u[1];
        acc = vfmaq_n_f32(acc, q[0], w*u[2]);
        acc = vfmaq_n_f32(acc, q[plane], w*t[2]);
        w = .5f*u[0]*t[1];
        acc = vfmaq_n_f32(acc, q[nx], w*u[2]);
        acc = vfmaq_n_f32(acc, q[nx+plane], w*t[2]);
        w = .5f*t[0]*u[1];
        acc = vfmaq_n_f32(acc, q[1], w*u[2]);
        acc = vfmaq_n_f32(acc, q[1+plane], w*t[2]);
        w = .5f*t[0]*t[1];
        acc = vfmaq_n_f32(acc, q[1+nx], w*u[2]);
        acc = vfmaq_n_f32(acc, q[1+nx+plane], w*t[2]);
        Vec h = transform(r0,r1,r2,acc);
        out[0] = h[0];
        out[1] = h[1];
        out[2] = h[2];
    }
}

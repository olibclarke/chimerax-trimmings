#include <metal_stdlib>
using namespace metal;
// One group per independent pose. All 4-step segments run in this dispatch.
// A transform a,b means a*u+b, with a stored by columns.
struct Transform {
    float3x3 a;
    float3 b;
};
inline Transform append(Transform x, Transform y) { return {x.a * y.a, x.a * y.b + x.b}; }
// Centered voxel differences and trilinear interpolation in the native
// sampler's operation order. Out-of-domain gradients are zero.
inline float3 grad(device const float *v, uint3 size, Transform t, float3 u) {
    float3 p = fma(t.a[2], float3(u.z), fma(t.a[0], float3(u.x), t.a[1] * u.y)) + t.b;
    if (!all(p >= 1) || !all(p < float3(size - 2)))
        return 0;
    uint3 i = uint3(p);
    float3 frac = p - float3(i);
    uint sy = size.x, sz = sy * size.y;
    uint base = i.x + i.y * sy + i.z * sz;
    float3 g = 0;
#pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint x = j >> 2, y = (j >> 1) & 1, z = j & 1;
        uint k = base + x + sy * y + sz * z;
        float3 delta = float3(v[k + 1] - v[k - 1], v[k + sy] - v[k - sy], v[k + sz] - v[k - sz]);
        float3 w = select(1.0f - frac, frac, bool3(x != 0, y != 0, z != 0));
        g = fma(delta, float3(.5f * w.x * w.y * w.z), g);
    }
    return transpose(t.a) * g;
}
// Reduce in two stages. The 256-thread group has eight 32-lane SIMD
// groups. All threads read the same sum before any pose update.
inline float3 sum_group(float3 v, threadgroup float3 *buf, uint id, uint lane, uint sg, uint sgs) {
    float3 part = simd_sum(v);
    if (lane == 0)
        buf[sg] = part;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float3 total = simd_sum(lane < sgs ? buf[lane] : float3(0));
    threadgroup_barrier(mem_flags::mem_threadgroup);
    return total;
}
inline float max_group(float v, threadgroup float *buf, uint lane, uint sg, uint sgs) {
    float part = simd_max(v);
    if (lane == 0)
        buf[sg] = part;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    float total = simd_max(lane < sgs ? buf[lane] : 0.f);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    return total;
}
kernel void
shape_refine(device const float *v [[buffer(0)]], device float4 *out [[buffer(1)]],
             constant uint *shape [[buffer(2)]], device const packed_float3 *pts [[buffer(3)]],
             device const float *weight [[buffer(4)]], constant float4 *rows [[buffer(5)]],
             device const packed_float3 *center [[buffer(6)]],
             uint k [[threadgroup_position_in_grid]], uint id [[thread_position_in_threadgroup]],
             uint lane [[thread_index_in_simdgroup]], uint sg [[simdgroup_index_in_threadgroup]],
             uint sgs [[simdgroups_per_threadgroup]], uint width [[threads_per_threadgroup]]) {
    threadgroup float3 sums[32];
    threadgroup float maxes[32];
    uint3 size = uint3(shape[0], shape[1], shape[2]);
    uint n = shape[3], steps = shape[4];
    float minimum = as_type<float>(shape[5]);
    float3 c = center[k];
    pts += k * n;
    Transform grid = {transpose(float3x3(rows[0].xyz, rows[1].xyz, rows[2].xyz)),
                      float3(rows[0].w, rows[1].w, rows[2].w)};
    Transform identity = {float3x3(1.f), float3(0)};
    Transform move = identity;
    // Match locate_maximum's sum-product step sequence (translation,
    // rotation, translation, rotation), then adapt the voxel step.
    float h = .5f;
    uint step = 0;
    for (; step < steps && h > minimum; step += 4) {
        Transform outer = append(grid, move);
        Transform seg = identity;
#pragma clang loop unroll(disable)
        for (uint j = 0; j < 4; j++) {
            Transform m = append(outer, seg);
            float3 dir = 0;
            bool rot = (j & 1) != 0;
            for (uint i = id; i < n; i += width) {
                float3 u = pts[i];
                float3 g = grad(v, size, m, u);
                dir = fma(float3(weight[i]), rot ? cross(u - c, g) : g, dir);
            }
            dir = sum_group(dir, sums, id, lane, sg, sgs);
            Transform inc = identity;
            if (!rot) {
                float norm = length(m.a * dir);
                if (norm > 0)
                    inc.b = dir * (h / norm);
            } else if (length(dir) > 0 && n > 1) {
                float3 a = normalize(dir);
                float mm = 0;
                for (uint i = id; i < n; i += width) {
                    float3 d = m.a * cross(a, float3(pts[i]) - c);
                    mm = max(mm, dot(d, d));
                }
                float far = sqrt(max_group(mm, maxes, lane, sg, sgs));
                float angle = far > 0 ? h / far : 0;
                float co = cos(angle), si = sin(angle);
                float3x3 skew =
                    float3x3(float3(0, a.z, -a.y), float3(-a.z, 0, a.x), float3(a.y, -a.x, 0));
                inc.a = float3x3(co) + si * skew + (1.f - co) * float3x3(a * a.x, a * a.y, a * a.z);
                inc.b = c - inc.a * c;
            }
            seg = append(seg, inc);
        }
        float mm = 0;
        float3x3 da = outer.a * (seg.a - identity.a);
        float3 db = outer.a * seg.b;
        for (uint i = id; i < n; i += width) {
            float3 d = da * float3(pts[i]) + db;
            mm = max(mm, dot(d, d));
        }
        float far = sqrt(max_group(mm, maxes, lane, sg, sgs));
        h = far < h ? h * .5f : min(.5f, h * 1.2f);
        move = append(move, seg);
    }
    if (id == 0) {
        float3x3 mat = transpose(move.a);
        out[k * 3] = float4(mat[0], move.b.x);
        out[k * 3 + 1] = float4(mat[1], move.b.y);
        out[k * 3 + 2] = float4(mat[2], move.b.z);
    }
}

// Two real orientations share a complex transform. A single real target
// makes the output channels independent after the inverse transform.
// Dimensions have 64 or 96 samples, so each line fits in 32 SIMD lanes
// with 2 or 3 complex values per lane.
typedef float2 C;
inline C mul(C a, C b) { return fma(a.xx, b, float2(-a.y, a.y) * b.yx); }
inline C conjc(C a) { return C(a.x, -a.y); }
inline float mix2(float a, float b, float f) { return fma(a, 1.f - f, b * f); }
inline float interp(device const float *v, uint s, float2 f) {
    return mix2(mix2(v[0], v[1], f.x), mix2(v[s], v[s + 1], f.x), f.y);
}
inline float sample3(device const float *v, uint3 size, constant float4 *r, float3 xyz) {
    float3 a = float3(r[0].x, r[1].x, r[2].x), b = float3(r[0].y, r[1].y, r[2].y);
    float3 c = float3(r[0].z, r[1].z, r[2].z), d = float3(r[0].w, r[1].w, r[2].w);
    float3 p = fma(c, xyz.zzz, fma(a, xyz.xxx, b * xyz.y)) + d;
    if (!all(p >= 0) || !all(p < float3(size - 1)))
        return 0;
    uint3 i = uint3(p);
    float3 t = p - float3(i);
    uint stride = size.x * size.y;
    v += i.x + size.x * i.y + stride * i.z;
    return mix2(interp(v, size.x, t.xy), interp(v + stride, size.x, t.xy), t.z);
}
// 32-point DIF followed, after multiplication, by DIT in the inverse direction.
// Keep the natural DIF bit-reversed output order throughout the convolution.
inline C fwd(C a, uint l, constant C *tw) {
#pragma unroll
    for (int h = 16; h >= 1; h >>= 1) {
        C q = simd_shuffle_xor(a, ushort(h));
        a = (l & h) ? mul(q - a, tw[(l & (h - 1)) * (16 / h)]) : a + q;
    }
    return a;
}
inline C inv(C a, uint l, constant C *tw) {
#pragma unroll
    for (int h = 1; h <= 16; h <<= 1) {
        if (l & h)
            a = mul(a, conjc(tw[(l & (h - 1)) * (16 / h)]));
        C q = simd_shuffle_xor(a, ushort(h));
        a = (l & h) ? q - a : a + q;
    }
    return a;
}
inline void forward(thread C &a, thread C &b, thread C &c, uint n, uint l, constant C *tw) {
    if (n == 64) {
        C t = a - b;
        a += b;
        b = mul(t, tw[32 + l]);
    } else {
        C m = b + c, d = b - c;
        C u = fma(m, float2(-0.5), a), v = d.yx * C(0.8660254037844386f, -0.8660254037844386f);
        a += m;
        b = mul(u + v, tw[64 + l]);
        c = mul(u - v, tw[96 + l]);
        c = fwd(c, l, tw);
    }
    a = fwd(a, l, tw);
    b = fwd(b, l, tw);
}
inline void inverse(thread C &a, thread C &b, thread C &c, uint n, uint l, constant C *tw) {
    a = inv(a, l, tw);
    b = inv(b, l, tw);
    if (n == 64) {
        b = mul(b, conjc(tw[32 + l]));
        C t = a - b;
        a += b;
        b = t;
    } else {
        c = inv(c, l, tw);
        b = mul(b, conjc(tw[64 + l]));
        c = mul(c, conjc(tw[96 + l]));
        C m = b + c, d = b - c;
        C u = fma(m, float2(-0.5), a), v = d.yx * C(-0.8660254037844386f, 0.8660254037844386f);
        a += m;
        b = u + v;
        c = u - v;
    }
}
kernel void shape_fft(device const float *source [[buffer(0)]],
                      device const C *target [[buffer(1)]], device const C *input [[buffer(2)]],
                      device C *output [[buffer(3)]], device uint2 *peaks [[buffer(4)]],
                      constant uint *p [[buffer(5)]], constant float *grid [[buffer(6)]],
                      constant float4 *rows [[buffer(7)]], constant C *tw [[buffer(8)]],
                      constant uint &stage [[buffer(9)]], uint3 pos [[thread_position_in_grid]],
                      uint lid [[thread_index_in_threadgroup]]) {
    uint3 size = uint3(p[0], p[1], p[2]);
    uint s = p[3], X = p[4], Y = p[5], Z = p[6], w = p[7], h = p[8], d = p[9], dist = p[10],
         pad = s / 2;
    uint l = pos.x % 32, j = pos.x / 32, pair = pos.z;
    C a, b, c = C(0);
    if (stage == 0) {
        // X transform, using two real rotations per complex line.
        uint y = j % s, z = j / s;
        C v[2] = {C(0), C(0)};
        rows += 6 * pair;
        for (uint i = 0; i < 2; ++i) {
            uint x = l + i * 32;
            if (x < s) {
                float3 xyz = float3(grid[s - x - 1], grid[2 * s - y - 1], grid[3 * s - z - 1]);
                v[i] = C(sample3(source, size, rows, xyz), sample3(source, size, rows + 3, xyz));
            }
        }
        a = v[0];
        b = v[1];
        forward(a, b, c, X, l, tw);
        output += ((pair * s + z) * X + l) * s + y;
        output[0] = a;
        output[32 * s] = b;
        if (X == 96)
            output[64 * s] = c;
    } else if (stage == 1) {
        // Y transform. Each stage transposes for contiguous input reads.
        uint x = j % X, z = j / X;
        input += (pair * s * X + j) * s;
        a = l < s ? input[l] : C(0);
        b = l + 32 < s ? input[l + 32] : C(0);
        forward(a, b, c, Y, l, tw);
        output += ((pair * X + x) * Y + l) * s + z;
        output[0] = a;
        output[32 * s] = b;
        if (Y == 96)
            output[64 * s] = c;
    } else if (stage == 2) {
        // Z transform, convolution, then inverse Z. Trim to target depth.
        uint y = j % Y, x = j / Y;
        input += (pair * X * Y + j) * s;
        a = l < s ? input[l] : C(0);
        b = l + 32 < s ? input[l + 32] : C(0);
        forward(a, b, c, Z, l, tw);
        target += j * Z + l;
        a = mul(a, target[0]);
        b = mul(b, target[32]);
        if (Z == 96)
            c = mul(c, target[64]);
        inverse(a, b, c, Z, l, tw);
        output += pair * d * X * Y + j;
        if (l >= pad && l - pad < d)
            output[(l - pad) * X * Y] = a;
        if (l + 32 - pad < d)
            output[(l + 32 - pad) * X * Y] = b;
        if (Z == 96 && l + 64 - pad < d)
            output[(l + 64 - pad) * X * Y] = c;
    } else if (stage == 3) {
        // Inverse Y, trim to target height.
        uint x = j % X, z = j / X;
        input += (pair * d * X + j) * Y + l;
        a = input[0];
        b = input[32];
        if (Y == 96)
            c = input[64];
        inverse(a, b, c, Y, l, tw);
        output += (pair * d + z) * h * X + x;
        if (l >= pad && l - pad < h)
            output[(l - pad) * X] = a;
        if (l + 32 - pad < h)
            output[(l + 32 - pad) * X] = b;
        if (Y == 96 && l + 64 - pad < h)
            output[(l + 64 - pad) * X] = c;
    } else if (stage == 4) {
        // Inverse X, trim to target width.
        input += (pair * d * h + j) * X + l;
        a = input[0];
        b = input[32];
        if (X == 96)
            c = input[64];
        inverse(a, b, c, X, l, tw);
        output += (pair * d * h + j) * w;
        if (l >= pad && l - pad < w)
            output[l - pad] = a;
        if (l + 32 - pad < w)
            output[l + 32 - pad] = b;
        if (X == 96 && l + 64 - pad < w)
            output[l + 64 - pad] = c;
    } else {
        // Argmax with first-index ties, then suppress a cube around the first peak.
        uint id = pair;
        input += (id / 2) * d * h * w;
        threadgroup float vals[8];
        threadgroup uint inds[8];
        uint3 peak = uint3(0);
        for (uint round = 0; round < 2; ++round) {
            float best = -INFINITY;
            uint k = 0xffffffff;
            for (uint i = lid; i < d * h * w; i += 256) {
                float score = input[i][id % 2];
                if (score > best) {
                    if (round) {
                        uint3 ijk = uint3(i % w, i / w % h, i / (w * h));
                        if (all(abs(int3(ijk) - int3(peak)) <= dist))
                            continue;
                    }
                    k = i;
                    best = score;
                }
            }
            float m = simd_max(best);
            uint win = simd_min(best == m ? k : 0xffffffff);
            if (l == 0) {
                vals[lid / 32] = m;
                inds[lid / 32] = win;
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            best = l < 8 ? vals[l] : -INFINITY;
            k = l < 8 ? inds[l] : 0xffffffff;
            m = simd_max(best);
            win = simd_min(best == m ? k : 0xffffffff);
            if (lid == 0)
                peaks[id * 2 + round] = uint2(as_type<uint>(m), win);
            peak = uint3(win % w, win / w % h, win / (w * h));
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }
}

"""Optional Apple Silicon kernels for ShapeAlign.

The command imports this module lazily. No device or library is initialized
at import time. Unsupported workloads return None for CPU dispatch. Hardware
errors propagate so the caller can discard the entire stage and retry on CPU.
"""

import ctypes as ct
from contextlib import ExitStack, contextmanager
from functools import lru_cache
from pathlib import Path
import platform
import weakref

import numpy as np


class _Size(ct.Structure):
    _fields_ = [('width', ct.c_size_t), ('height', ct.c_size_t), ('depth', ct.c_size_t)]


class _Bindings:
    """Typed Objective-C messages for ChimeraX builds without PyObjC."""

    def __init__(self):
        if platform.system() != 'Darwin' or platform.machine() != 'arm64':
            raise RuntimeError('ShapeAlign Metal requires native Apple Silicon ChimeraX.')
        objc = ct.CDLL('/usr/lib/libobjc.A.dylib')
        metal = ct.CDLL('/System/Library/Frameworks/Metal.framework/Metal')
        ptr, size, string = ct.c_void_p, ct.c_size_t, ct.c_char_p

        def bind(lib, name, result, *args):
            return ct.CFUNCTYPE(result, *args)((name, lib))

        selector = bind(objc, 'sel_registerName', ptr, string)
        cls = bind(objc, 'objc_getClass', ptr, string)

        def method(name, result=ptr, *args):
            send = bind(objc, 'objc_msgSend', result, ptr, ptr, *args)
            sel = selector(name.encode())
            return lambda obj, *values: send(obj, sel, *values)

        self.push = bind(objc, 'objc_autoreleasePoolPush', ptr)
        self.pop = bind(objc, 'objc_autoreleasePoolPop', None, ptr)
        self.release = method('release', None)
        self.device = bind(metal, 'MTLCreateSystemDefaultDevice', ptr)
        self.name = method('name')
        self.limit = method('maxBufferLength', size)
        self.queue = method('newCommandQueue')
        self.ns = cls(b'NSString')
        self.text = method('stringWithUTF8String:', ptr, string)
        self.utf8 = method('UTF8String', string)
        self.description = method('localizedDescription')
        self.options = cls(b'MTLCompileOptions')
        self.new = method('new')
        self.fast_math = method('setFastMathEnabled:', None, ct.c_bool)
        self.library = method('newLibraryWithSource:options:error:', ptr, ptr, ptr, ptr)
        self.function = method('newFunctionWithName:', ptr, ptr)
        self.pipeline = method('newComputePipelineStateWithFunction:error:', ptr, ptr, ptr)
        self.simd = method('threadExecutionWidth', size)
        self.threads = method('maxTotalThreadsPerThreadgroup', size)
        self.upload = method('newBufferWithBytes:length:options:', ptr, ptr, size, size)
        self.allocate = method('newBufferWithLength:options:', ptr, size, size)
        self.contents = method('contents')
        self.command = method('commandBuffer')
        self.encoder = method('computeCommandEncoder')
        self.select = method('setComputePipelineState:', None, ptr)
        self.buffer = method('setBuffer:offset:atIndex:', None, ptr, size, size)
        self.inline = method('setBytes:length:atIndex:', None, ptr, size, size)
        self.dispatch = method('dispatchThreads:threadsPerThreadgroup:', None, _Size, _Size)
        self.end = method('endEncoding', None)
        self.commit = method('commit', None)
        self.wait = method('waitUntilCompleted', None)
        self.status = method('status', size)
        self.error = method('error')

    def keep(self, scope, obj, error=None):
        if not obj:
            msg = self.utf8(self.description(error)) if error else None
            raise RuntimeError(msg.decode(errors='replace') if msg else 'Metal object unavailable.')
        scope.callback(self.release, obj)
        return obj

    def default_device(self, scope):
        device = self.device()
        if not device:
            raise RuntimeError('No Metal device is available to ChimeraX.')
        return self.keep(scope, device)

    def device_name(self, device):
        name = self.utf8(self.name(device))
        if not name:
            raise RuntimeError('Cannot identify the default Metal device.')
        return name.decode()

    def constants(self, encoder, start, *arrays):
        for i, a in enumerate(arrays, start):
            if not a.flags.c_contiguous or not 0 < a.nbytes <= 4096:
                raise ValueError('Invalid Metal inline argument.')
            self.inline(encoder, a.ctypes.data, a.nbytes, i)


@lru_cache(maxsize=1)
def _bindings():
    return _Bindings()


def probe():
    """Identify the default device without compiling shaders or running kernels."""
    api = _bindings()
    with ExitStack() as scope:
        scope.callback(api.pop, api.push())
        return api.device_name(api.default_device(scope))


def _volume(a):
    # The grids in the native fitter contain at most 16 million voxels.
    # Keep strides and offsets in the shader well within 32-bit indices.
    return a.ndim == 3 and a.dtype == np.float32 and min(a.shape) >= 2 and a.size <= 16_000_000


def _reference_fft(field, dims, scale):
    from scipy.fft import fftn

    def permutation(n):
        # The shader does a radix 2 or 3 transform followed by 32-point
        # transforms in bit-reversed order. Arrange the CPU target to match.
        rev = np.array([int(format(i, '05b')[::-1], 2) for i in range(32)])
        return np.concatenate([rev * (n // 32) + i for i in range(n // 32)])

    f = fftn(field, dims[::-1]).transpose(2, 1, 0)
    return np.ascontiguousarray(f[np.ix_(*map(permutation, dims))] / scale, np.complex64)


class Metal:
    """Share two pipelines, never retaining user maps or poses between calls."""

    def __init__(self):
        api = self.api = _bindings()
        with ExitStack() as scope, ExitStack() as owned:
            scope.callback(api.pop, api.push())
            self.device = api.default_device(owned)
            self.device_name = api.device_name(self.device)
            self.limit = api.limit(self.device)
            self.queue = api.keep(owned, api.queue(self.device))
            options = api.keep(scope, api.new(api.options))
            api.fast_math(options, False)
            source = Path(__file__).with_suffix('.metal').read_bytes()
            error = ct.c_void_p()
            lib = api.library(self.device, api.text(api.ns, source), options, ct.byref(error))
            api.keep(scope, lib, error)

            def pipeline(name):
                func = api.keep(scope, api.function(lib, api.text(api.ns, name)))
                p = api.keep(owned, api.pipeline(self.device, func, ct.byref(error)), error)
                if api.simd(p) != 32 or api.threads(p) < 256:
                    raise RuntimeError('Metal kernels require 32 lanes and 256-thread groups.')
                return p

            self.optimizer = pipeline(b'shape_refine')
            self.fft = pipeline(b'shape_fft')
            weakref.finalize(self, owned.pop_all().close)

    def _buffer(self, scope, data):
        nbytes = data.nbytes if isinstance(data, np.ndarray) else data
        if not 0 < nbytes <= self.limit:
            raise MemoryError('Buffer exceeds Metal allocation limits.')
        if isinstance(data, np.ndarray):
            if not data.flags.c_contiguous:
                raise ValueError('Metal buffer input must be contiguous.')
            buf = self.api.upload(self.device, data.ctypes.data, nbytes, 0)
        else:
            buf = self.api.allocate(self.device, nbytes, 0)
        return self.api.keep(scope, buf)

    @contextmanager
    def _encode(self, pipeline):
        api = self.api
        pool = api.push()
        try:
            cmd = api.command(self.queue)
            enc = api.encoder(cmd)
            if not enc:
                raise RuntimeError('Failed to create a Metal compute encoder.')
            try:
                api.select(enc, pipeline)
                yield enc
            finally:
                api.end(enc)
            api.commit(cmd)
            api.wait(cmd)
            if api.status(cmd) != 4:  # MTLCommandBufferStatusCompleted
                msg = api.utf8(api.description(api.error(cmd)))
                raise RuntimeError(msg.decode(errors='replace') if msg else 'Metal command failed.')
        finally:
            api.pop(pool)

    def _read(self, buf, dest):
        ptr = self.api.contents(buf)
        if not ptr or not dest.flags.c_contiguous:
            raise RuntimeError('Cannot read Metal result buffer.')
        ct.memmove(dest.ctypes.data, ptr, dest.nbytes)

    def refine(self, points, weights, field, xyz_to_ijk, candidates, denominator,
               *, steps=240, minimum=.01, sampling=None, checkpoint=None):
        """Optimize independent sum-product poses and score them in native code."""
        from chimerax.geometry import Place
        from chimerax.map_fit.fitmap import volume_values

        if not len(candidates):
            return []
        count = len(points)
        if (not _volume(field) or min(field.shape) < 4 or not 0 < count <= 131072
                or points.shape != (count, 3) or weights.shape != (count,)
                or not 0 < steps <= 240 or steps % 4 or not 0 < minimum < .5
                or not np.isfinite(denominator) or denominator <= 0):
            return None
        api = self.api
        rows = np.ascontiguousarray(xyz_to_ijk.matrix, np.float32)
        shape = np.array((*field.shape[::-1], count, steps, np.float32(minimum).view('u4')), np.uint32)
        weights64 = weights.astype(np.float64)
        # Limit temporary point storage and the interval between cancel checks.
        batch = min(128, 1_536_000 // count)
        results = []
        with ExitStack() as inputs:
            inputs.callback(api.pop, api.push())
            grid = self._buffer(inputs, np.ascontiguousarray(field))
            mass = self._buffer(inputs, np.ascontiguousarray(weights, np.float32))
            for start in range(0, len(candidates), batch):
                if checkpoint:
                    checkpoint()
                subset = candidates[start:start + batch]
                placed = np.ascontiguousarray([p.transform_points(points) for p in subset], np.float32)
                centers = np.ascontiguousarray(placed.mean(axis=1, dtype=np.float64), np.float32)
                values = np.empty((len(subset), 3, 4), np.float32)
                with ExitStack() as buffers:
                    output = self._buffer(buffers, values.nbytes)
                    coords = self._buffer(buffers, placed)
                    pivots = self._buffer(buffers, centers)
                    with self._encode(self.optimizer) as enc:
                        for index, buf in ((0, grid), (1, output), (3, coords), (4, mass), (6, pivots)):
                            api.buffer(enc, buf, 0, index)
                        api.constants(enc, 2, shape)
                        api.constants(enc, 5, rows)
                        api.dispatch(enc, _Size(len(subset) * 256, 1, 1), _Size(256, 1, 1))
                    self._read(output, values)
                rot = values[:, :, :3]
                if (not np.isfinite(values).all()
                        or not np.allclose(rot.transpose(0, 2, 1) @ rot, np.eye(3), atol=.0005)
                        or np.any(np.linalg.det(rot) <= 0)):
                    raise ArithmeticError('Metal returned a non-rigid pose.')
                for i, initial in enumerate(subset):
                    if checkpoint and i % 16 == 0:
                        checkpoint()
                    pose = Place(matrix=values[i].astype(float)) * initial
                    samples = volume_values(points, xyz_to_ijk * pose, field)
                    score = float(np.dot(weights64, samples))
                    if sampling is not None:
                        score *= sampling
                    score /= denominator
                    if not np.isfinite(score):
                        raise ArithmeticError('Metal refinement produced a nonfinite score.')
                    results.append((score, pose, start + i))
        if checkpoint:
            checkpoint()
        return sorted(results, key=lambda r: r[0], reverse=True)

    def peaks(self, source, origin, step, side, poses, field, scale, distance, *, checkpoint=None):
        """Return the two separated maxima per rotation, or None for CPU search.

        The caller passes rotations without translations and scale equal to the
        geometric mean of the grid energies. Indices refer to field.ravel().
        """
        n = int(side)
        if (not len(poses) or n != side or not 1 <= n < 64 or not n % 2
                or not _volume(field) or max(field.shape) + n // 2 > 96
                or not 0 <= distance < max(field.shape) or not np.isfinite(scale) or scale <= 0):
            return None
        src = source.matrix()
        if not _volume(src):
            return None
        # The retained central crop needs padding by half the odd template
        # width. Any circularly wrapped tail falls strictly before that crop.
        dims = tuple(64 if v + n // 2 <= 64 else 96 for v in field.shape[::-1])
        x, y, z = dims
        d, h, w = field.shape
        target = _reference_fft(field, dims, scale * (x * y * z))
        p = np.array([*src.shape[::-1], n, x, y, z, w, h, d, distance], np.uint32)
        axis = np.arange(n, dtype=np.float32)
        axis *= step
        grid = np.tile(axis, (3, 1))
        grid += np.asarray(origin)[:, None]
        tw = np.exp(-2j * np.pi * np.concatenate([np.arange(32) / q for q in (32, 64, 96, 48)]))
        tw = tw.astype(np.complex64)
        # A pair of rotations occupies a complex volume. Bound each of the two
        # alternating scratch allocations to 64 MiB, even for 96-cubed FFTs.
        pair_bytes = 8 * max(x * n * n, x * y * n, x * y * d, x * d * h, w * d * h)
        pairs = min(20, (len(poses) + 1) // 2, min(self.limit, 64 << 20) // pair_bytes)
        if not pairs:
            return None
        batch = 2 * pairs
        lines = (n * n, x * n, x * y, x * d, h * d, 8)
        out = np.empty((len(poses), 2, 2), np.uint32)
        api = self.api
        with ExitStack() as buffers:
            buffers.callback(api.pop, api.push())
            src_buf = self._buffer(buffers, np.ascontiguousarray(src))
            target_buf = self._buffer(buffers, target)
            a = self._buffer(buffers, pair_bytes * pairs)
            b = self._buffer(buffers, pair_bytes * pairs)
            peaks = self._buffer(buffers, batch * 16)
            for start in range(0, len(poses), batch):
                if checkpoint:
                    checkpoint()
                subset = poses[start:start + batch]
                tf = source.xyz_to_ijk_transform
                rows = np.array([(tf * r.inverse()).matrix for r in subset], np.float32)
                if len(rows) % 2:
                    rows = np.concatenate([rows, rows[-1:]])
                with self._encode(self.fft) as enc:
                    api.buffer(enc, src_buf, 0, 0)
                    api.buffer(enc, target_buf, 0, 1)
                    api.buffer(enc, peaks, 0, 4)
                    api.constants(enc, 5, p, grid, rows, tw)
                    for k, length in enumerate(lines):
                        a, b = b, a
                        api.buffer(enc, a, 0, 2)
                        api.buffer(enc, b, 0, 3)
                        stage = ct.c_uint(k)
                        api.inline(enc, ct.byref(stage), 4, 9)
                        groups = len(rows) if k == 5 else len(rows) // 2
                        api.dispatch(enc, _Size(32 * length, 1, groups),
                                     _Size(256 if k == 5 else 128, 1, 1))
                self._read(peaks, out[start:start + len(subset)])
        if checkpoint:
            checkpoint()
        values = out[:, :, 0].view(np.float32)
        indices = out[:, :, 1]
        if np.any(indices >= field.size) or not np.isfinite(values).all():
            # A suppression cube may have covered the entire second search.
            return None
        return values, indices

"""Optional sum-product acceleration for ShapeAlign's numerical workers."""

from pathlib import Path


def cached_library():
    """Find or build the worker dylib without invoking an Apple installer shim."""
    import hashlib
    import os
    import platform
    import subprocess
    import tempfile

    if platform.system() != 'Darwin' or platform.machine() != 'arm64':
        return None
    source = Path(__file__).with_suffix('.c')
    digest = hashlib.sha256(source.read_bytes()).hexdigest()[:24]
    cache = Path.home() / 'Library' / 'Caches' / 'ChimeraX' / 'ShapeAlign'
    cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    target = cache / f'gradients-{digest}.dylib'
    for path in (cache, target):
        if path.is_symlink():
            return None
        if path.exists():
            st = path.stat()
            if st.st_uid != os.getuid() or st.st_mode & 0o022:
                return None
    if target.is_file():
        return str(target)

    tools = Path('/Library/Developer/CommandLineTools')
    xcode = Path('/Applications/Xcode.app/Contents/Developer')
    # /usr/bin/clang may prompt to install developer tools when run in a GUI.
    for clang, sdk in (
        (tools / 'usr/bin/clang', tools / 'SDKs/MacOSX.sdk'),
        (xcode / 'Toolchains/XcodeDefault.xctoolchain/usr/bin/clang',
         xcode / 'Platforms/MacOSX.platform/Developer/SDKs/MacOSX.sdk'),
    ):
        if clang.is_file() and sdk.is_dir():
            with tempfile.TemporaryDirectory(dir=cache) as directory:
                library = Path(directory) / target.name
                subprocess.run([clang, '-isysroot', sdk, '-O3', '-ffp-contract=off',
                                '-dynamiclib', source, '-o', library],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                               timeout=15, check=True)
                library.replace(target)
            return str(target)
    return None


class NativeGradients:
    """One instance per worker. Scratch space is local to a single pose."""

    def __init__(self, library, worker_count):
        import ctypes as ct

        self.lib = ct.CDLL(library)
        ptr, size = ct.c_void_p, ct.c_int
        self.lib.shape_differences.argtypes = [ptr, ptr, size, size, size]
        self.lib.shape_gradients.argtypes = [ptr, size, size, size, ptr, ptr, size, ptr]
        self.lib.shape_differences.restype = self.lib.shape_gradients.restype = None
        # At most 128 MiB per process and 512 MiB of extra gradients overall.
        self.max_voxels = min(8_388_608, 33_554_432 // worker_count)

    def refine(self, points, weights, field, transform, steps, minimum):
        """Match the native four-step optimizer, omitting its unused statistics."""
        import numpy as np
        from chimerax.geometry import identity, norm, rotation, translation, vector
        from chimerax.map import _map
        from chimerax.map_fit.fitmap import angle_step, maximum_ijk_motion

        if (field.dtype != np.float32 or field.ndim != 3 or min(field.shape) < 4
                or field.size > self.max_voxels or points.ndim != 2 or points.shape[1] != 3
                or points.dtype != np.float32 or not points.flags.c_contiguous
                or not 0 < len(points) <= 2**31-1 or steps % 4):
            return None
        field = np.ascontiguousarray(field)
        dims = field.shape[::-1]
        differences = np.empty((*field.shape, 4), np.float32)
        grid = differences.ctypes.data
        self.lib.shape_differences(field.ctypes.data, grid, *dims)
        gradients = np.empty_like(points)
        inp, out = points.ctypes.data, gradients.ctypes.data
        center = points.sum(axis=0, dtype=np.float64) / len(points)
        motion = identity()
        size = .5
        for _ in range(steps // 4):
            if size <= minimum:
                break
            outer = transform * motion
            segment = identity()
            for rotate in (False, True, False, True):
                current = outer * segment
                matrix = current.matrix
                if matrix.dtype != np.float64 or matrix.shape != (3, 4) or not matrix.flags.c_contiguous:
                    return None
                self.lib.shape_gradients(grid, *dims, matrix.ctypes.data, inp, len(points), out)
                if rotate:
                    axis = _map.torque(points, weights, gradients, center)
                    length = norm(axis)
                    if length and len(points) > 1:
                        axis /= length
                        angle = angle_step(axis, points, center, current, size)
                    else:
                        axis, angle = (0, 0, 1), 0.
                    increment = rotation(axis, angle, center)
                else:
                    direction = vector.vector_sum(weights, gradients)
                    length = norm(np.dot(matrix[:, :3], direction))
                    increment = translation(direction * (size / length) if length else (0, 0, 0))
                segment = segment * increment
            distance = maximum_ijk_motion(points, outer, segment)
            size = .5 * size if distance < size else min(.5, 1.2 * size)
            motion = motion * segment
        return motion

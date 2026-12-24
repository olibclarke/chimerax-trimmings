"""Live, camera-aligned slab averages for ChimeraX. Load with runscript.

    slabview #1 mask #2 fsc #3
    slabview #1 mask #2 center mask backend cpu
    slabview #1 center cofr thickness 12 sigma 1.4 width 150
    slabview stop
"""

import math
import platform

import numpy as np


def _matrix(volume):
    # Keep the native arrays alive even if hidden maps leave the display cache.
    data = volume.full_matrix()
    if min(data.shape) < 2:
        from chimerax.core.errors import UserError
        raise UserError(f"#{volume.id_string} must be a 3D volume.")
    return data.astype(np.float32) if data.dtype == np.float16 else data


def _mask_geometry(data, step):
    """Estimate a center and rotation-independent field width from a soft mask."""
    stride = max(1, math.ceil(max(data.shape) / 96))
    sample = np.clip(data[::stride, ::stride, ::stride], 0, 1)
    if not np.isfinite(sample).all() or not sample.any():
        return None, 0
    center = []
    for axis, n in enumerate(sample.shape):
        profile = sample.sum(axis=tuple(i for i in range(3) if i != axis), dtype=np.float64)
        center.append(round(stride * np.average(np.arange(n), weights=profile)))
    ijk = np.array(center[::-1])
    support = np.column_stack(np.nonzero(sample > .1))[:, ::-1] * stride
    radius = np.linalg.norm((support - ijk) * step, axis=1).max(initial=0)
    return ijk, 2.16 * radius


def _scene_grid(volume):
    return volume.scene_position * volume.data.ijk_to_xyz_transform


def _view_frame(view):
    """Center the XY crop on screen at the pivot depth, and cut XZ through the pivot."""
    camera = view.camera
    pivot = np.asarray(view.center_of_rotation, dtype=float)
    right, up, eye = camera.position.axes()
    delta = camera.position.origin() - pivot
    # A fixed off-screen pivot must not undo a pan. Both slabs retain the
    # screen's X center, so their crossing stays registered with the main view.
    anchor = pivot + np.dot(delta, right) * right + np.dot(delta, up) * up
    y = -np.dot(delta, up)
    w, h = view.window_size
    if camera.name == "mono":
        # Use the actual frustum at this depth. camera.view_width uses the
        # small-angle approximation and distance to a possibly off-axis point.
        horizontal = 2 * np.dot(delta, eye) * math.tan(math.radians(camera.field_of_view) / 2)
    else:
        try:
            horizontal = camera.view_width(anchor)
        except NotImplementedError:
            # Specialized projection cameras may have no single field width.
            horizontal = 0
    span = horizontal * min(w, h) / max(1, w)
    return anchor, y, span


def _native_apple_silicon():
    return platform.system() == "Darwin" and platform.machine() == "arm64"


def _backend(request):
    if request == "auto":
        return "metal" if _native_apple_silicon() else "cpu"
    return request


def _rotate_view(view, panel, dx, dy, roll_position=None):
    """Follow native ChimeraX drag directions in the chosen panel's frame."""
    angle = .5 * math.hypot(dx, dy)
    if not angle:
        return
    right, up, eye = view.camera.position.axes()
    vertical = eye if panel else up
    if roll_position is None:
        axis = dy * right + dx * vertical  # Qt y increases downwards.
    else:
        # The XZ panel faces -Y, even though its slice offsets use +Y.
        axis = np.cross(right, vertical)
        x, y = roll_position
        if dx * y - dy * x < 0:
            angle = -angle
    # Keep the 3D pivot and the scene coordinates of every map and mask.
    view.rotate(axis, angle)


def _plane_transforms(grids, axes, center, offsets):
    """Map physical (right, up, depth) offsets to each input's own ijk frame."""
    from chimerax.geometry import Place

    right, up, eye = axes
    for vertical, normal, offset in ((up, eye, offsets[0]), (eye, up, offsets[1])):
        plane = Place(axes=(right, vertical, normal), origin=center + offset * normal)
        yield tuple(grid.inverse() * plane for grid in grids)


def _sample_grid(width, thickness, step):
    # Odd image size places the central pixel exactly on the pivot. Sampling
    # stays fixed throughout rotation, including the frame after motion stops.
    side = min(641, max(129, 2 * round((width / step - 1) / 2) + 1))
    depth = max(1, round(thickness / step))
    # Reuse a small block for thick slabs instead of allocating the whole stack.
    block = min(depth, max(1, 1_000_000 // (side * side)))
    # Interpolate adjacent depths for each row while the same source voxels
    # are still cached. Share both the full block and any tail across workers.
    points = np.empty((side, block, side, 3), np.float32)
    x = (np.arange(side) - side // 2) * (width / side)
    points[..., 0] = x
    points[..., 1] = -x[:, None, None]  # QImage rows run from top to bottom.
    dz = thickness / depth
    points[..., 2] = ((np.arange(block) - (depth - 1) / 2) * dz)[:, None]
    tail = np.ascontiguousarray(points[:, :depth % block])
    return points, depth, dz, tail


def _average(data, transform, samples):
    from chimerax.geometry import Place, translation
    from chimerax.map_data import interpolate_volume_data

    points, depth, dz, tail = samples
    side, block = points.shape[:2]
    plane = np.zeros((side, side), np.float32)
    work = np.empty(block * side * side, np.float32)
    for start in range(0, depth, block):
        xyz = (points if depth - start >= block else tail).reshape(-1, 3)
        tf = transform if start == 0 else transform * translation((0, 0, start * dz))
        values, outside = interpolate_volume_data(xyz, tf, data, values=work[:len(xyz)])
        if len(outside):
            # ChimeraX needs a neighbor for linear interpolation, so even the
            # last voxel center is classified as outside. Retain that face.
            ijk = tf.transform_points(np.take(xyz, outside, axis=0), in_place=True)
            end = np.array(data.shape[::-1], np.float32) - 1
            high = end + 1e-5
            face = (ijk[:, 0] >= -1e-5) & (ijk[:, 0] <= high[0])
            for j in (1, 2):
                face &= (ijk[:, j] >= -1e-5) & (ijk[:, j] <= high[j])
            if face.any():
                edge = np.clip(ijk[face], 0, np.nextafter(end, 0))
                values[outside[face]] = interpolate_volume_data(edge, Place(), data)[0]
        plane += values.reshape(side, -1, side).sum(axis=1)
    plane /= depth
    return plane


# Apple Silicon acceleration is optional. Metal integrates the same float32
# samples as ChimeraX. Smoothing, contour extraction and contrast stay on CPU.
_METAL_SOURCE = r"""
#include <metal_stdlib>
using namespace metal;

inline float blend(float a, float b, float t) {
    return fma(a, 1.0f-t, b*t);
}

inline float bilinear(device const float *v, uint stride, float2 t) {
    return blend(blend(v[0], v[1], t.x),
                 blend(v[stride], v[stride+1], t.x), t.y);
}

kernel void slab(device const float *v [[buffer(0)]],
                 device float *output [[buffer(1)]],
                 constant uint *shape [[buffer(2)]],
                 constant float *grid [[buffer(3)]],
                 device const float4 *rows [[buffer(4)]],
                 uint2 pos [[thread_position_in_grid]]) {
    uint3 size = uint3(shape[0], shape[1], shape[2]);
    uint n = shape[3], block = shape[4], depth = shape[5];
    float x = grid[pos.x], y = -grid[pos.y];
    float3 end = float3(size-1);
    uint stride = size.x * size.y;
    float total = 0;
    for (uint start=0; start<depth; start+=block, rows+=3) {
        float3 a = float3(rows[0].x, rows[1].x, rows[2].x);
        float3 b = float3(rows[0].y, rows[1].y, rows[2].y);
        float3 c = float3(rows[0].z, rows[1].z, rows[2].z);
        float3 d = float3(rows[0].w, rows[1].w, rows[2].w);
        float3 xy = fma(a, float3(x), b*y);
        float sum = 0;
        for (uint k=0; k<min(block, depth-start); ++k) {
            float3 p = fma(c, float3(grid[n+k]), xy) + d;
            if (any(p < 0) || any(p >= end)) {
                if (!all(p >= -1e-5f) || !all(p <= end+1e-5f)) continue;
                p = clamp(p, float3(0), nextafter(end, float3(0)));
            }
            uint3 i = uint3(p);
            float3 t = p - float3(i);
            device const float *u = v + i.x + i.y*size.x + i.z*stride;
            sum += blend(bilinear(u, size.x, t.xy),
                         bilinear(u+stride, size.x, t.xy), t.z);
        }
        total += sum;
    }
    output[pos.y*n + pos.x] = total;
}
"""


class _Metal:
    """Retain a read-only GPU snapshot per volume, shared by both views."""

    def __init__(self, arrays):
        import ctypes as ct
        import weakref
        from contextlib import ExitStack

        if not _native_apple_silicon():
            raise RuntimeError("Metal slabs require native Apple Silicon ChimeraX.")
        # ChimeraX ships without PyObjC. Give each message a fixed signature
        # (in particular, MTLSize is passed by value on arm64).
        objc = ct.CDLL("/usr/lib/libobjc.A.dylib")
        metal = ct.CDLL("/System/Library/Frameworks/Metal.framework/Metal")
        ptr, size, string = ct.c_void_p, ct.c_size_t, ct.c_char_p

        class Size(ct.Structure):
            _fields_ = [("width", size), ("height", size), ("depth", size)]

        def bind(lib, name, result, *args):
            return ct.CFUNCTYPE(result, *args)((name, lib))

        selector = bind(objc, "sel_registerName", ptr, string)
        cls = bind(objc, "objc_getClass", ptr, string)

        def method(name, result=ptr, *args):
            call = bind(objc, "objc_msgSend", result, ptr, ptr, *args)
            sel = selector(name.encode())
            return lambda obj, *values: call(obj, sel, *values)

        self._push = bind(objc, "objc_autoreleasePoolPush", ptr)
        self._pop = bind(objc, "objc_autoreleasePoolPop", None, ptr)
        self._release = method("release", None)
        self._new = method("newBufferWithBytes:length:options:", ptr, ptr, size, size)
        self._output = method("newBufferWithLength:options:", ptr, size, size)
        self._command = method("commandBuffer")
        self._encoder = method("computeCommandEncoder")
        self._pipeline = method("setComputePipelineState:", None, ptr)
        self._buffer = method("setBuffer:offset:atIndex:", None, ptr, size, size)
        self._bytes = method("setBytes:length:atIndex:", None, ptr, size, size)
        self._dispatch = method("dispatchThreads:threadsPerThreadgroup:", None, Size, Size)
        self._end = method("endEncoding", None)
        self._commit = method("commit", None)
        self._wait = method("waitUntilCompleted", None)
        self._status = method("status", size)
        self._contents = method("contents")
        self._size = Size
        self._description = method("localizedDescription")
        self._error = method("error")
        self._utf8 = method("UTF8String", string)
        self.shapes = [a.shape[::-1] for a in arrays]
        with ExitStack() as scope, ExitStack() as owned:
            scope.callback(self._pop, self._push())
            error = ptr()

            def keep(obj, stack=owned):
                if not obj:
                    raise RuntimeError(self._message(error))
                stack.callback(self._release, obj)
                return obj

            self.device = keep(bind(metal, "MTLCreateSystemDefaultDevice", ptr)())
            self.device_name = self._utf8(method("name")(self.device)).decode()
            limit = method("maxBufferLength", size)(self.device)
            if any(a.size > 0xffffffff or a.size*4 > limit for a in arrays):
                raise RuntimeError("A volume exceeds the Metal buffer size limit.")
            self.queue = keep(method("newCommandQueue")(self.device))
            options = keep(method("new")(cls(b"MTLCompileOptions")), scope)
            method("setFastMathEnabled:", None, ct.c_bool)(options, False)
            ns = method("stringWithUTF8String:", ptr, string)
            text = cls(b"NSString")
            compile_source = method("newLibraryWithSource:options:error:", ptr, ptr, ptr, ptr)
            lib = keep(compile_source(self.device, ns(text, _METAL_SOURCE.encode()),
                                      options, ct.byref(error)), scope)
            func = keep(method("newFunctionWithName:", ptr, ptr)(lib, ns(text, b"slab")), scope)
            pipeline = method("newComputePipelineStateWithFunction:error:", ptr, ptr, ptr)
            self.pipeline = keep(pipeline(self.device, func, ct.byref(error)))
            self.buffers = []
            for a in arrays:
                a = np.ascontiguousarray(a, np.float32)
                self.buffers.append(keep(self._new(self.device, a.ctypes.data, a.nbytes, 0)))
            # Workers keep this instance alive even if a window is closed
            # while a command is in flight.
            weakref.finalize(self, owned.pop_all().close)

    def _message(self, error):
        msg = self._utf8(self._description(error))
        return msg.decode() if msg else "Metal device or buffer unavailable."

    def average(self, index, transform, samples):
        import ctypes as ct
        from chimerax.geometry import translation

        points, depth, dz, _ = samples
        n, block = points.shape[:2]
        shape = np.array((*self.shapes[index], n, block, depth), np.uint32)
        # Reuse the exact float32 sample positions and block translations
        # used by _average. The two 1-D tables fit within setBytes' 4 KiB.
        grid = np.concatenate((points[0, 0, :, 0], points[0, :, 0, 2]))
        rows = np.array([transform.matrix if not i else
                         (transform * translation((0, 0, i*dz))).matrix
                         for i in range(0, depth, block)], np.float32)
        plane = np.empty((n, n), np.float32)
        pool = self._push()
        out = matrices = None
        try:
            out = self._output(self.device, plane.nbytes, 0)
            matrices = self._new(self.device, rows.ctypes.data, rows.nbytes, 0)
            cmd = self._command(self.queue)
            if not out or not matrices or not cmd:
                raise RuntimeError("Could not allocate Metal slab buffers.")
            enc = self._encoder(cmd)
            if not enc:
                raise RuntimeError("Metal encoder unavailable.")
            self._pipeline(enc, self.pipeline)
            self._buffer(enc, self.buffers[index], 0, 0)
            self._buffer(enc, out, 0, 1)
            self._bytes(enc, shape.ctypes.data, shape.nbytes, 2)
            self._bytes(enc, grid.ctypes.data, grid.nbytes, 3)
            self._buffer(enc, matrices, 0, 4)
            self._dispatch(enc, self._size(n, n, 1), self._size(16, 8, 1))
            self._end(enc)
            self._commit(cmd)
            self._wait(cmd)
            if self._status(cmd) != 4:  # MTLCommandBufferStatusCompleted
                raise RuntimeError(self._message(self._error(cmd)))
            ct.memmove(plane.ctypes.data, self._contents(out), plane.nbytes)
        finally:
            self._release(matrices)
            self._release(out)
            self._pop(pool)
        plane /= depth
        return plane


def _layer(data, transform, samples, sigma_px, metal=None, index=0):
    """One worker per layer and view. Never access the GUI or live models here."""
    plane = (metal.average(index, transform, samples) if metal is not None
             else _average(data, transform, samples))
    if sigma_px is None:
        from contourpy import contour_generator
        return plane, contour_generator(z=plane).lines(.5)
    if sigma_px:
        from scipy.ndimage import gaussian_filter
        plane = gaussian_filter(plane, sigma_px)
    return plane, None


def _grayscale(density, masks):
    # The FSC region takes precedence for setting contrast. Never multiply
    # the density by a mask. Solvent and density outside a mask stay visible.
    samples = density
    for mask in reversed(masks):
        region = density[mask > .52]
        if region.size:
            samples = region
            break
    white = np.percentile(samples, 99.7)
    black = -.11 * white
    if white <= 0:
        black, white = samples.min(), samples.max()
    levels = (density - black) / (white - black or 1.)
    return np.rint(255 * np.clip(levels, 0, 1)).astype(np.uint8)


def _bar(width):
    if .09 <= 50 / width <= .35:
        return 50
    unit = 10 ** math.floor(math.log10(width * .3))
    return next(k * unit for k in (5, 2, 1) if k * unit <= width * .3)


def _contour_polylines(lines, side):
    """Divide long contours into short Qt strokes, preserving every segment."""
    from Qt.QtCore import QByteArray, QDataStream
    from Qt.QtGui import QPolygonF

    # Qt's antialiased stroker is expensive on paths with thousands of
    # vertices. Consecutive pieces share an endpoint. Coordinates are pixel
    # centers, normalized so the same polygons work after a window resize.
    segments = 80
    for line in lines:
        points = ((line + .5) / side).astype(">f8")
        for start in range(0, len(points) - 1, segments):
            part = points[start:start + segments + 1]
            # Qt's QPolygonF stream format is a count followed by double
            # coordinate pairs. Transfer in bulk to avoid a Python QPointF
            # allocation for every vertex.
            stream = QDataStream(QByteArray(len(part).to_bytes(4, "big") + part.tobytes()))
            poly = QPolygonF()
            stream >> poly
            yield poly


def _make_tool(session, volumes, arrays, labels, center, thickness, sigma, width, step, pivot,
               backend="auto", link_zoom=True):
    from concurrent.futures import ThreadPoolExecutor
    from Qt.QtCore import QEvent, QPointF, QRectF, QSize, Qt, QTimer
    from Qt.QtGui import QColor, QImage, QPainter, QPen, QPolygonF
    from Qt.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QGridLayout,
                              QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget)
    from chimerax.core.models import REMOVE_MODELS
    from chimerax.core.tools import ToolInstance
    from chimerax.mouse_modes.std_modes import RotateMouseMode
    from chimerax.ui import MainToolWindow

    class XZRotate(RotateMouseMode):
        def _rotate(self, axis, angle):
            # In XZ, screen right, up and out correspond to X, Z and -Y.
            x, y, z = axis
            super()._rotate((x, -z, y), angle)

    touch_types = (QEvent.Type.TouchBegin, QEvent.Type.TouchUpdate,
                   QEvent.Type.TouchEnd, QEvent.Type.TouchCancel)
    modes = session.ui.mouse_modes

    class Panel(QWidget):
        def __init__(self, parent, viewer, index):
            super().__init__(parent)
            self.viewer, self.index = viewer, index
            self.image = None
            self.drag_position = None
            self.trackpad = None
            self.setCursor(Qt.CursorShape.OpenHandCursor)
            self.setToolTip("Drag or swipe with two fingers to rotate all views.\n"
                            "Twist or drag near an edge to roll. Pinch to zoom.\n"
                            "Wheel or Shift-swipe to move this slab. Triangles mark the other slab.")

        def enable_trackpad(self):
            # Use the same gesture recognition and per-frame coalescing as the
            # graphics window, with separate touch state and no global rebinding.
            try:
                from chimerax.mouse_modes.trackpad import MultitouchTrackpad
                self.setAttribute(Qt.WidgetAttribute.WA_AcceptTouchEvents)
                self.rotation = (XZRotate if self.index else RotateMouseMode)(session)
                tp = MultitouchTrackpad(session, self)
                tp.set_graphics_window(self)
                self.trackpad = tp
            except (ImportError, AttributeError, RuntimeError) as error:
                self.setAttribute(Qt.WidgetAttribute.WA_AcceptTouchEvents, False)
                if self.index == 0:
                    session.logger.warning(f"Slab trackpad gestures unavailable. {error}")

        def event(self, event):
            if event.type() in touch_types and self.trackpad is not None and not self.viewer.closed:
                tp, main = self.trackpad, modes.trackpad
                tp.enable_multitouch(main._touch_handler is not None)
                if tp._touch_handler is not None:
                    tp.trackpad_speed = main.trackpad_speed
                    tp._twist_scaling = main._twist_scaling
                    self.touchEvent(event)
                    event.accept()
                    return True
            return super().event(event)

        def _dispatch_touch_event(self, event):
            if self.viewer.closed:
                return
            self.rotation.speed = modes.named_mode("rotate").speed
            if event.two_finger_trans is not None:
                if "shift" in event.modifiers:
                    self.move_slab(event.wheel_value)
                    return
                self.rotation.touchpad_two_finger_trans(event)
            elif event.two_finger_twist is not None:
                self.rotation.touchpad_two_finger_twist(event)
            elif event.two_finger_scale is not None:
                modes.named_mode("zoom").touchpad_two_finger_scale(event)
            elif event.three_finger_trans is not None:
                modes.named_mode("translate").touchpad_three_finger_trans(event)
            self.viewer.refresh()

        def mousePressEvent(self, event):
            if event.button() != Qt.MouseButton.LeftButton:
                return super().mousePressEvent(event)
            self.drag_position = pos = event.position()
            # Lock the gesture on press, using the square image's outer 10%.
            radius = max(abs(pos.x() - self.width()/2), abs(pos.y() - self.height()/2))
            self.roll = (radius >= .4 * min(self.width(), self.height())
                         or bool(event.modifiers() & Qt.KeyboardModifier.ControlModifier))
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
            event.accept()

        def _drag(self, pos):
            delta = pos - self.drag_position
            self.drag_position = pos
            if not self.viewer.closed and not delta.isNull():
                roll = (pos.x() - self.width()/2, pos.y() - self.height()/2) if self.roll else None
                _rotate_view(session.main_view, self.index, delta.x(), delta.y(), roll)
                self.viewer.refresh()

        def mouseMoveEvent(self, event):
            if self.drag_position is None or not event.buttons() & Qt.MouseButton.LeftButton:
                return super().mouseMoveEvent(event)
            self._drag(event.position())
            event.accept()

        def mouseReleaseEvent(self, event):
            if self.drag_position is None or event.button() != Qt.MouseButton.LeftButton:
                return super().mouseReleaseEvent(event)
            self._drag(event.position())
            self.drag_position = None
            self.setCursor(Qt.CursorShape.OpenHandCursor)
            event.accept()

        def wheelEvent(self, event):
            # macOS also emits wheel events for a two-finger swipe.
            if self.trackpad is None or not self.trackpad.discard_trackpad_wheel_event(event):
                self.move_slab(event.angleDelta().y() / 120)
            event.accept()

        def move_slab(self, delta):
            self.viewer.offsets[self.index] += delta * min(volumes[0].data.step)
            self.viewer.refresh()

        def present(self, result, span, cross, position):
            (density, _), *layers = result
            pixels = _grayscale(density, [mask for mask, _ in layers])
            n = len(pixels)
            self.image = QImage(pixels.data, n, n, pixels.strides[0],
                                QImage.Format.Format_Grayscale8).convertToFormat(QImage.Format.Format_RGB32)
            self.paths = [list(_contour_polylines(lines, n)) for _, lines in layers]
            self.span, self.cross, self.position = span, cross, position
            self.update()

        def paintEvent(self, event):
            p = QPainter(self)
            p.fillRect(self.rect(), QColor("#0d1823"))
            if self.image is None:
                p.end()
                return
            p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            side = min(self.width(), self.height())
            p.translate((self.width() - side) / 2, (self.height() - side) / 2)
            p.drawImage(QRectF(0, 0, side, side), self.image)
            p.save()
            p.scale(side, side)
            for paths, button, (_, color) in zip(self.paths, self.viewer.buttons, labels):
                if button.isChecked():
                    for ink, weight in (("#99000000", 2.8), (color, 1.45)):
                        pen = QPen(QColor(ink), weight / side)
                        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                        p.setPen(pen)
                        for path in paths:
                            p.drawPolyline(path)
            p.restore()
            y = side * (.5 - self.cross / self.span)
            if 0 <= y <= side:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor("#c0daea"))
                for x, d in ((0, 7), (side, -7)):
                    p.drawPolygon(QPolygonF([QPointF(x, y-4), QPointF(x+d, y), QPointF(x, y+4)]))
            name, normal = (("XY", "Z"), ("XZ", "Y"))[self.index]
            length = _bar(self.span)
            p.setPen(QColor("#f4f9ff"))
            p.drawText(10, 20, f"{name}    {normal} {self.position:+.1f} Å")
            p.drawText(10, side-16, f"{length:g} Å")
            p.setPen(QPen(QColor("#ffffff"), 2))
            p.drawLine(QPointF(10, side-9), QPointF(10 + length * side / self.span, side-9))
            p.end()

    class Stack(QWidget):
        """Fit the largest two equal squares that the side dock allows."""
        gap = 4

        def __init__(self, viewer):
            super().__init__()
            self.setMinimumSize(112, 224 + self.gap)
            self.panels = [Panel(self, viewer, i) for i in (0, 1)]

        def sizeHint(self):
            return QSize(300, 600 + self.gap)

        def resizeEvent(self, event):
            # Keep the controls adjacent even in a tall, narrow dock.
            self.setMaximumHeight(2 * self.width() + self.gap)
            w, h = self.width(), self.height()
            side = max(1, min(w, (h - self.gap) // 2))
            x = (w - side) // 2
            for i, panel in enumerate(self.panels):
                panel.setGeometry(x, i * (side + self.gap), side, side)

    class SlabView(ToolInstance):
        SESSION_SAVE = False

        def __init__(self):
            super().__init__(session, "Slab averages")
            self.tool_window = MainToolWindow(self)
            area = self.tool_window.ui_area
            root = QVBoxLayout(area)
            root.setContentsMargins(5, 5, 5, 5)
            root.setSpacing(4)
            stack = Stack(self)
            self.panels = stack.panels
            root.addWidget(stack, 1)
            legend = QHBoxLayout()
            legend.setSpacing(5)
            legend.addWidget(QLabel(f"Map #{volumes[0].id_string}"))
            self.buttons = []
            for volume, (label, color) in zip(volumes[1:], labels):
                button = QPushButton(f"{label} #{volume.id_string}")
                button.setToolTip(f"Toggle the 0.5 contour of {volume.name}")
                button.setCheckable(True)
                button.setChecked(True)
                button.setStyleSheet("QPushButton {padding: 3px 5px; border: 1px solid #526477;"
                                     "border-radius: 4px;} QPushButton:checked {background: #101d2c;"
                                     "color: " + color + ";}")
                for panel in self.panels:
                    button.toggled.connect(lambda checked, p=panel: p.update())
                legend.addWidget(button)
                self.buttons.append(button)
            legend.addStretch()
            self.device = QLabel()
            legend.addWidget(self.device)
            root.addLayout(legend)
            options = QGridLayout()
            options.setSpacing(4)
            options.setColumnStretch(0, 1)
            options.setColumnStretch(1, 1)
            root.addLayout(options)
            self.center = QComboBox()
            self.center.addItem("Main view", "view")
            self.center.addItem("Pivot", "cofr")
            if pivot is not None:
                self.center.addItem(f"Mask #{volumes[1].id_string}", "mask")
            self.center.addItem("Map box", "box")
            self.center.setCurrentIndex(self.center.findData(center))
            self.center.setToolTip("Follow the main view or center both slabs on a point.")
            options.addWidget(self.center, 0, 0)
            self.center.currentIndexChanged.connect(self.reset)
            reset = QPushButton("Reset offsets")
            reset.clicked.connect(self.reset)
            options.addWidget(reset, 0, 1)

            def spin(label, value, low, high, increment):
                control = QDoubleSpinBox()
                control.setRange(low, high)
                control.setSingleStep(increment)
                control.setPrefix(label + " ")
                control.setSuffix(" Å")
                control.setKeyboardTracking(False)
                control.setValue(value)
                control.valueChanged.connect(self.refresh)
                return control

            self.thickness = spin("Slab", thickness, .01, 200, step)
            self.thickness.setToolTip("Thickness of each slab average")
            self.sigma = spin("σ", sigma, 0, 20, .2)
            self.sigma.setToolTip("Gaussian smoothing of density only")
            options.addWidget(self.thickness, 1, 0)
            options.addWidget(self.sigma, 1, 1)
            self.link_zoom = QCheckBox("Link zoom")
            self.link_zoom.setChecked(link_zoom)
            self.link_zoom.setToolTip("Match the shorter dimension of the main view at the rotation pivot.")
            self.width = spin("Width", width, 1, 10000, 10)
            self.width.setDisabled(link_zoom)
            self.link_zoom.toggled.connect(self.width.setDisabled)
            self.link_zoom.toggled.connect(self.refresh)
            options.addWidget(self.link_zoom, 2, 0)
            options.addWidget(self.width, 2, 1)
            root.addStretch()
            self.offsets = [0., 0.]
            self.pivot = pivot
            self.closed = False
            self.backend = _backend(backend)
            self.device.setText("Metal…" if self.backend == "metal" else "CPU")
            self.metal = None
            self.uploading = self.invalid = False
            self.samples = self.sampling = self.last = None
            self.jobs = None
            self.pool = ThreadPoolExecutor(max_workers=2 * len(volumes), thread_name_prefix="slabview")
            self.timer = QTimer(area)
            self.timer.timeout.connect(self.finish)
            self.handlers = [session.triggers.add_handler("frame drawn", self.refresh),
                             session.triggers.add_handler(REMOVE_MODELS, self.removed)]
            for v in volumes:
                v.add_volume_change_callback(self.changed)
            self.tool_window.manage(placement="side")
            for panel in self.panels:
                panel.enable_trackpad()
            # A change to cofr alone does not request a ChimeraX redraw.
            self.idle = QTimer(area)
            self.idle.timeout.connect(self.check_view)
            self.idle.start(100)
            self.refresh()

        def check_view(self):
            if not self.closed and self.jobs is None and self.panels[0].isVisible():
                self.refresh()

        def reset(self, *_):
            self.offsets[:] = (0., 0.)
            self.refresh()

        def changed(self, v, reason):
            if reason in ("data values changed", "coordinates changed"):
                if reason == "data values changed":
                    arrays[volumes.index(v)] = _matrix(v)
                    # A value change may modify the same NumPy array in place.
                    # Discard any old snapshot, including an in-flight upload.
                    self.metal = None
                    self.invalid = bool(self.jobs)
                    if len(volumes) > 1 and v is volumes[1]:
                        self.pivot, _ = _mask_geometry(arrays[1], v.data.step)
                self.last = None
                if v is volumes[0]:
                    self.sampling = None
                    self.thickness.setSingleStep(min(v.data.step))
                self.refresh()

        def refresh(self, *_):
            if self.closed:
                return
            # Only one pair can be in flight. Read the latest pose on completion,
            # so dragging cannot build up a queue of stale orientations.
            if self.jobs:
                self.pending = True
                self.finish()
                return
            if self.backend == "metal" and self.metal is None:
                self.uploading = True
                self.jobs = [self.pool.submit(_Metal, tuple(arrays))]
                self.timer.start(5)
                return
            grids = tuple(_scene_grid(v) for v in volumes)
            view = session.main_view
            axes = view.camera.position.axes()
            box = grids[0] * (np.array(volumes[0].data.size) // 2)
            anchor = box
            mode = self.center.currentData()
            offsets = tuple(self.offsets)
            span = self.width.value()
            if mode == "view" or self.link_zoom.isChecked():
                screen, cross_y, view_span = _view_frame(view)
                if self.link_zoom.isChecked() and view_span > 0:
                    span = min(self.width.maximum(), max(self.width.minimum(), view_span))
                    if abs(span - self.width.value()) >= .005:
                        self.width.blockSignals(True)
                        self.width.setValue(span)
                        self.width.blockSignals(False)
            if mode == "view":
                anchor = screen
                offsets = offsets[0], offsets[1] + cross_y
            elif mode == "cofr":
                anchor = view.center_of_rotation
            elif mode == "mask" and self.pivot is not None:
                anchor = grids[1] * self.pivot
            thick, blur = self.thickness.value(), self.sigma.value()
            key = (span, thick, blur, offsets, axes.tobytes(), tuple(anchor),
                   tuple(g.matrix.tobytes() for g in grids))
            if key == self.last:
                return
            self.last, self.pending = key, False
            if self.sampling != (span, thick):
                self.samples = _sample_grid(span, thick, min(volumes[0].data.step))
                self.sampling = (span, thick)
            self.render_span, self.render_offsets = span, offsets
            self.positions = axes[[2, 1]] @ (anchor - box) + offsets
            sigma_px = blur * self.samples[0].shape[0] / span
            self.jobs = [
                self.pool.submit(_layer, a, tf, self.samples, None if j else sigma_px,
                                 self.metal, j)
                for transforms in _plane_transforms(grids, axes, anchor, offsets)
                for j, (a, tf) in enumerate(zip(arrays, transforms))
            ]
            self.timer.start(5)

        def finish(self):
            if self.closed or not self.jobs or not all(job.done() for job in self.jobs):
                return
            self.timer.stop()
            jobs, self.jobs = self.jobs, None
            uploading, self.uploading = self.uploading, False
            if self.invalid:
                self.invalid = False
                self.refresh()
                return
            if self.backend == "metal":
                error = next((j.exception() for j in jobs if j.exception() is not None), None)
                if error is not None:
                    self.backend, self.metal, self.last = "cpu", None, None
                    self.device.setText("CPU")
                    self.device.setToolTip(str(error))
                    session.logger.warning(f"Slab view switched to CPU. {error}")
                    self.refresh()
                    return
                if uploading:
                    self.metal = jobs[0].result()
                    self.device.setText("Metal")
                    self.device.setToolTip(self.metal.device_name)
                    session.logger.info(f"Slab view using Metal on {self.metal.device_name}.")
                    self.refresh()
                    return
            try:
                span, offsets = self.render_span, self.render_offsets
                n = len(volumes)
                for i, panel in enumerate(self.panels):
                    results = [job.result() for job in jobs[i*n:(i+1)*n]]
                    panel.present(results, span, offsets[1-i], self.positions[i])
            except Exception:
                session.logger.report_exception()
                self.delete()
                return
            if self.pending:
                self.refresh()

        def removed(self, name, models):
            if any(v in models for v in volumes):
                self.delete()

        def delete(self):
            if self.closed:
                return
            self.closed = True
            self.timer.stop()
            self.idle.stop()
            for panel in self.panels:
                if panel.trackpad is not None:
                    panel.trackpad.enable_multitouch(False)
            for handler in self.handlers:
                handler.remove()
            for v in volumes:
                v.remove_volume_change_callback(self.changed)
            self.pool.shutdown(wait=False, cancel_futures=True)
            arrays.clear()
            self.samples = self.jobs = self.metal = None
            if getattr(session, "_slabview", None) is self:
                session._slabview = None
            super().delete()

    return SlabView()


def stop(session):
    viewer = getattr(session, "_slabview", None)
    if viewer is not None:
        viewer.delete()


def slabview(session, density, mask=None, fsc=None, thickness=None, sigma=1.4,
             center="view", width=None, backend="auto"):
    from chimerax.core.errors import UserError

    if not session.ui.is_gui:
        raise UserError("Slab view requires the ChimeraX graphical interface.")
    volumes, labels = [density], []
    for volume, name, color in ((mask, "Mask", "#45defc"), (fsc, "FSC", "#ffac51")):
        if volume is not None:
            if volume in volumes:
                raise UserError("Choose different volumes for density and mask layers.")
            volumes.append(volume)
            labels.append((name, color))
    step = min(density.data.step)
    if thickness is None:
        thickness = (2 * round(4 / step) + 1) * step
    if not .01 <= thickness <= 200 or not 0 <= sigma <= 20 or (
            width is not None and not 1 <= width <= 10000):
        raise UserError("Use thickness 0.01–200 Å, sigma 0–20 Å and width 1–10000 Å.")
    arrays = [_matrix(v) for v in volumes]
    geometry = [_mask_geometry(a, v.data.step) for a, v in zip(arrays[1:], volumes[1:])]
    pivot = geometry[0][0] if geometry else None
    if center == "mask" and pivot is None:
        raise UserError("Centering on a mask requires a nonempty mask volume.")
    link_zoom = width is None and center in ("view", "cofr")
    if width is None:
        width = 0
        if center == "mask":
            point = _scene_grid(volumes[1]) * pivot
            for v, (ijk, span) in zip(volumes[1:], geometry):
                if ijk is not None:
                    width = max(width, span + 2 * np.linalg.norm(_scene_grid(v) * ijk - point))
        if not width:
            width = max(np.array(density.data.size) * density.data.step)
    stop(session)
    session._slabview = _make_tool(session, volumes, arrays, labels, center, thickness,
                                   sigma, width, step, pivot, backend=backend, link_zoom=link_zoom)
    return session._slabview


def register_command(logger):
    from chimerax.core.commands import CmdDesc, EnumOf, FloatArg, register
    from chimerax.map import MapArg

    register("slabview", CmdDesc(
        required=[("density", MapArg)],
        keyword=[("mask", MapArg), ("fsc", MapArg), ("thickness", FloatArg),
                 ("sigma", FloatArg), ("center", EnumOf(("view", "cofr", "mask", "box"))),
                 ("width", FloatArg), ("backend", EnumOf(("auto", "cpu", "metal")))],
        synopsis="Follow the camera with orthogonal slab means and optional mask contours"
    ), slabview, logger=logger)
    register("slabview stop", CmdDesc(synopsis="Close the live slab viewer"), stop, logger=logger)


if "session" in globals():
    register_command(session.logger)

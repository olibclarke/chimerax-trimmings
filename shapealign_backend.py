"""Lazy per-system backend selection for ShapeAlign on Apple Silicon.

Only synthetic timings and the machine configuration are persisted. The
session owns the Metal pipelines. All model and map data are per invocation.
"""
from contextlib import contextmanager, ExitStack
from hashlib import sha256
import importlib.util
import json
from math import isfinite
import os
from pathlib import Path
import platform
import tempfile

from chimerax.core.errors import CancelOperation, UserError

# Bump only if the benchmark or kernel behavior changes materially.
_REVISION = 1
_STAGES = ('refine', 'fft')


def _profile_path(system):
    digest = sha256(json.dumps(system, sort_keys=True).encode()).hexdigest()[:20]
    directory = Path.home() / 'Library' / 'Application Support' / 'ChimeraX' / 'ShapeAlign'
    return directory / f'calibration-{digest}.json'


def _read(path, system):
    try:
        record = json.loads(path.read_text(encoding='utf-8'))
        if record['system'] == system:
            for stage in _STAGES:
                t = record['times'][stage]
                if (type(t['agrees']) is not bool or
                        not all(type(t[k]) in (int, float) and isfinite(t[k]) and t[k] > 0
                                for k in ('cpu', 'metal'))):
                    return None
            return record['times']
    except (OSError, ValueError, KeyError, TypeError, OverflowError, RecursionError):
        pass
    return None


def _save(path, system, times):
    f = tempfile.NamedTemporaryFile(mode='w', dir=path.parent, encoding='utf-8', delete=False)
    tmp = Path(f.name)
    try:
        with f:
            json.dump(dict(system=system, times=times), f, allow_nan=False, indent=2)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


@contextmanager
def _lock(path):
    """Another running ChimeraX may already be calibrating this system."""
    import fcntl
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.with_suffix('.lock').open('a') as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
        else:
            yield True


def _metal_module():
    path = Path(__file__).resolve().with_name('shapealign_metal.py')
    spec = importlib.util.spec_from_file_location('_shapealign_metal', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Backend:
    """One device and calibration record shared by commands in this session."""

    def __init__(self, cpu_count):
        self.engine = None
        self.times = None
        self.failure = None
        self.disabled = set()
        self.path = None
        self.saved = False
        if platform.system() != 'Darwin' or platform.machine() != 'arm64':
            self.failure = 'Metal requires native Apple Silicon ChimeraX'
            return
        try:
            self.module = _metal_module()
            device = self.module.probe()
            if not device:
                raise RuntimeError('No Metal device')
            self.system = dict(revision=_REVISION, device=device, architecture=platform.machine(),
                               cpu_count=cpu_count)
            self.path = _profile_path(self.system)
            self.times = _read(self.path, self.system)
            self.saved = self.times is not None
        except Exception as e:
            self.failure = str(e).rstrip('.')

    def preferred(self, stage):
        if self.failure is not None or stage in self.disabled or self.times is None:
            return 'cpu'
        t = self.times[stage]
        # Require a modest win over the optimized CPU, to avoid noise-driven choices.
        return 'metal' if t['agrees'] and t['metal'] < .95 * t['cpu'] else 'cpu'

    def description(self):
        if self.failure is not None:
            return f'Optimized CPU ({self.failure}).'
        device = self.system['device']
        if self.times is None:
            return f'{device}. Automatic selection will calibrate on the first eligible fit.'
        details = []
        for stage, label in (('refine', 'Refinement'), ('fft', 'FFT search')):
            t = self.times[stage]
            choice = 'Metal' if self.preferred(stage) == 'metal' else 'CPU'
            note = ', result check failed' if not t['agrees'] else ''
            if stage in self.disabled:
                note = ', Metal failed in this session'
            details.append(f"{label} uses {choice} (CPU {1000*t['cpu']:.1f} ms, "
                           f"Metal {1000*t['metal']:.1f} ms{note})")
        scope = 'Saved on this Mac' if self.saved else 'Session only'
        return f"{device}. {scope}. " + '. '.join(details) + '.'

    def _device(self):
        if self.engine is None:
            self.engine = self.module.Metal()
        return self.engine

    def calibrate(self, session, measure, force=False):
        if self.failure is not None or (self.times is not None and not force):
            return
        try:
            with ExitStack() as stack:
                try:
                    acquired = stack.enter_context(_lock(self.path))
                except OSError as e:
                    session.logger.warning(f'ShapeAlign will keep calibration in memory. {e}')
                    acquired = None
                if acquired is False:
                    session.logger.info('Another ChimeraX is calibrating ShapeAlign. Using CPU for now.')
                    return
                if not force and acquired:
                    self.times = _read(self.path, self.system)
                    if self.times is not None:
                        self.saved = True
                        return
                session.logger.status('Calibrating ShapeAlign on synthetic data…', blank_after=0)
                try:
                    self.times = measure(session, self._device())
                    self.saved = False
                finally:
                    session.logger.status('')
                if acquired:
                    try:
                        _save(self.path, self.system, self.times)
                        self.saved = True
                    except OSError as e:
                        session.logger.warning(f'ShapeAlign could not persist calibration. {e}')
        except (UserError, CancelOperation):
            raise
        except Exception as e:
            self.failure = f'calibration unavailable, {e}'
            self.engine = None
            session.logger.warning(f'ShapeAlign will use optimized CPU. {e}')
            return
        if not force:
            session.logger.info('ShapeAlign calibration complete. ' + self.description())

    def device(self, session, stage, preference, measure):
        if preference == 'cpu' or self.failure is not None or stage in self.disabled:
            return None
        if preference == 'auto':
            self.calibrate(session, measure)
            if self.preferred(stage) != 'metal':
                return None
        return self._device()

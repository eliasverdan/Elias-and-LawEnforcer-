"""Put spectral_route_2026-09/scripts/_deps first on sys.path (E3F_FROZEN.txt numerical conventions: numpy 2.5.3,
scipy 1.18.1). Import this before numpy; it refuses to continue if numpy was already imported from elsewhere."""
import sys
import pathlib
DEPS = str(pathlib.Path(__file__).resolve().parents[3] / 'scripts' / '_deps')
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
_np = sys.modules.get('numpy')
if _np is not None and not str(getattr(_np, '__file__', '')).lower().startswith(DEPS.lower()):
    raise ImportError(f'e3f_deps: numpy was imported before _deps ({_np.__file__})')

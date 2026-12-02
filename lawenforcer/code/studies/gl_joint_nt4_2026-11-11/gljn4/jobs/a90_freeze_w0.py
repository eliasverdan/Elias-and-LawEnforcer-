# the freeze: gljn4_freeze.py run inside a worker (so that no third python process of this test is started)
import runpy, importlib, gljn4_common
importlib.reload(gljn4_common)
runpy.run_path(str(gljn4_common.HERE / "gljn4_freeze.py"), run_name="__main__")

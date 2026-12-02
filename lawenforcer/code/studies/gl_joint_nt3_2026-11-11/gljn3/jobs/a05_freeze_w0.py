# the freeze: gljn3_freeze.py run inside worker w0 (so that no third python process of this test is started)
import runpy, importlib, gljn3_common
importlib.reload(gljn3_common)
runpy.run_path(str(gljn3_common.HERE / 'gljn3_freeze.py'), run_name='__main__')

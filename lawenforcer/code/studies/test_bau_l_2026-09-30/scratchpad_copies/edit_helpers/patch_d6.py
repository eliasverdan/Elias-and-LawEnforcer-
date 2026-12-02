_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib
p = pathlib.Path(str(_REPO / "code/studies/test_bau_l_2026-09-30/deriv_checks.py"))
s = p.read_text(encoding='utf-8')
new = pathlib.Path(__file__).with_name('new_d6.py').read_text(encoding='utf-8')
start = s.index('def d6():')
end = s.index('# ' + '=' * 114 + '\ndef d7():')
s = s[:start] + new + s[end:]
p.write_bytes(s.encode('utf-8'))
print('patched', len(s))

# make_test_build.py  (18 Nov 2026)
# Builds the scratch copy S8_test.tex: S8.tex with \appendix and \input{APPENDIX}
# inserted before the section "Use of generative AI".  S8.tex already has an
# \appendix command later (before "Sources in the research record"); it is removed
# in the scratch copy only, so that the appendix letters are not reset.
# Run in this folder:  py -3.11 make_test_build.py
import io

BS = chr(92)
src = io.open('../S8.tex', encoding='utf-8', newline='').read().replace('\r\n', '\n')
mark = BS + 'section*{Use of generative AI}'
app = BS + 'appendix'
assert src.count(mark) == 1
n_before = sum(1 for line in src.split('\n') if line.strip() == app)
lines = [line for line in src.split('\n') if line.strip() != app]
src = '\n'.join(lines)
src = src.replace(mark, app + '\n' + BS + 'input{APPENDIX}\n\n' + mark)
io.open('S8_test.tex', 'w', encoding='utf-8', newline='\n').write(src)
print('existing appendix commands removed in the scratch copy:', n_before)

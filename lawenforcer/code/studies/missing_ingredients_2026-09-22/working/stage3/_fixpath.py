import sys
p = sys.argv[1]
b = open(p, 'rb').read()
good = rb'import sys; sys.path.insert(0, r"<repo>\spectral_route_2026-09\scripts\_deps")'
lines = b.split(b'\n')
for i, l in enumerate(lines):
    if l.startswith(b'import sys; sys.path.insert'):
        lines[i] = good
open(p, 'wb').write(b'\n'.join(lines))
print(open(p, 'rb').read().split(b'\n')[17])

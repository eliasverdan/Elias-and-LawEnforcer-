# Referee of Check M-J-FW: the format of my report (ASCII, LF, no line over 118 characters). It rewrites my own
# report with LF line ends if the editor left CR bytes; it touches no other file.
# usage: python -I format_check.py
import os

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.join(os.path.dirname(HERE), 'referee_fw.txt')
raw = open(P, 'rb').read()
if b'\r' in raw:
    raw = raw.replace(b'\r\n', b'\n').replace(b'\r', b'\n')
    open(P, 'wb').write(raw)
    print('CR bytes removed')
bad = [(i + 1, b) for i, b in enumerate(raw) if b > 126 or (b < 32 and b not in (10,))]
print('bytes %d ; non-ASCII or control bytes: %d %s' % (len(raw), len(bad), bad[:5]))
lines = raw.decode('ascii', 'replace').split('\n')
long = [(i + 1, len(x)) for i, x in enumerate(lines) if len(x) > 118]
print('lines %d ; longest %d ; over 118: %s' % (len(lines), max(len(x) for x in lines), long))
print('first line: %r' % lines[0])
print('ends with a newline: %s ; CR bytes now: %d' % (raw.endswith(b'\n'), raw.count(b'\r')))

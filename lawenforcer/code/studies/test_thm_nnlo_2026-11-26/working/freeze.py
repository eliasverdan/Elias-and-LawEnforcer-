import hashlib, pathlib, datetime
p = pathlib.Path(__file__).resolve().parents[1]
b = (p / 'PROTOCOL_THM2.txt').read_bytes()
m = b'----- marker: everything above this line is frozen -----'
h = hashlib.sha256(b[:b.index(m)]).hexdigest()
t = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
(p / 'FREEZE_THM2.txt').write_text(f'PROTOCOL_THM2.txt prefix (above marker) sha256 {h}\nfrozen {t} (UTC)\n', encoding='utf-8')
print(h, t)

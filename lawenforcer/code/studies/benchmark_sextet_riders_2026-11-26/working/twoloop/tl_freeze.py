import hashlib, pathlib, datetime
H = pathlib.Path(__file__).resolve().parent
b = (H / 'PROTOCOL_TL.txt').read_bytes()
M = b'----- marker: everything above this line is frozen -----'
h = hashlib.sha256(b[:b.index(M)]).hexdigest()
t = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
(H / 'FREEZE_TL.txt').write_text(f'PROTOCOL_TL.txt prefix sha256 {h}\nfrozen {t}\n', encoding='utf-8', newline='\n')
print(h, t)

"""SHA-256 (first 12 hex) of cited archive members, located by basename.
Reads members with zipfile only; nothing from the archive is executed.
Usage: python3 -IB cite.py ZIP... -- BASENAME..."""
import sys, zipfile, hashlib
a = sys.argv[1:]; k = a.index('--'); zips, names = a[:k], a[k+1:]
want = set(names); found = {}
for zp in zips:
    z = zipfile.ZipFile(zp)
    for i in z.infolist():
        b = i.filename.rsplit('/', 1)[-1]
        if b in want:
            h = hashlib.sha256()
            with z.open(i) as f:
                for c in iter(lambda: f.read(1 << 20), b''):
                    h.update(c)
            found.setdefault(b, []).append((zp.rsplit('/', 1)[-1], i.filename, h.hexdigest()[:12]))
for n in names:
    for zn, fn, hx in found.get(n, [('-', 'NOT FOUND', '-')]):
        print(f'{n}\t{hx}\t{zn}:{fn}')

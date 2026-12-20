"""Print an archive member with line numbers and its SHA-256 prefix (read-only, data only).
usage: python3 -IB show.py ZIP MEMBER [FIRST [LAST]]"""
import sys, zipfile, hashlib
z, m = sys.argv[1], sys.argv[2]
a = int(sys.argv[3]) if len(sys.argv) > 3 else 1
b = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
data = zipfile.ZipFile(z).read(m)
print('#', m, 'sha256', hashlib.sha256(data).hexdigest()[:12])
for i, line in enumerate(data.decode('utf-8', 'replace').splitlines(), 1):
    if a <= i <= b:
        print(f'{i:5d}  {line}')

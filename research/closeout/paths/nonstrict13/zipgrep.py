"""Read-only regex search over text members of the authors' archive (untrusted data: never
extracted, imported or executed).  Run with -I -X utf8:
  python -I -X utf8 zipgrep.py <zip> <member-glob> <regex> [max_hits]
Prints member:line: text for each hit."""
import fnmatch
import re
import sys
import zipfile

path, glob, pat = sys.argv[1], sys.argv[2], re.compile(sys.argv[3])
mx = int(sys.argv[4]) if len(sys.argv) > 4 else 400
n = 0
with zipfile.ZipFile(path) as z:
    for i in z.infolist():
        if not fnmatch.fnmatch(i.filename, glob) or i.file_size > 5_000_000:
            continue
        text = z.read(i).decode('utf-8', 'replace')
        for k, line in enumerate(text.splitlines(), 1):
            if pat.search(line):
                print(f'{i.filename}:{k}: {line[:220]}')
                n += 1
                if n >= mx:
                    sys.exit(0)
print(f'# {n} hits')

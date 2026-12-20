"""T5 inventory: every comparison in the live-arm code of the Lone Facet archive, by location.

Reads members straight out of proof-data.zip / proof-extra.zip with zipfile (nothing extracted,
imported or executed). Python members are parsed with ast (parsing does not run code); C members
are scanned with a regex after stripping comments and strings. The member list is the read-trace
index of the three live closers, ../lfread/archive_index_arms.tsv (code files only).

Output (TSV, one row per comparison operator): arm, member, sha256[:16], line, lang, context,
op, kind (strict / weak / eq / ne), zero (1 if one operand is the literal 0), one (1 if one operand
is the literal 1). No source text of the authors is written, only locations and operator classes.

  python -IB t5scan.py proof-data.zip proof-extra.zip ../lfread/archive_index_arms.tsv OUT.tsv
"""
import ast, csv, hashlib, re, sys, zipfile

KIND = {'<': 'strict', '>': 'strict', '<=': 'weak', '>=': 'weak', '==': 'eq', '!=': 'ne'}
PYOP = {ast.Lt: '<', ast.Gt: '>', ast.LtE: '<=', ast.GtE: '>=', ast.Eq: '==', ast.NotEq: '!='}


def lit(node, v):
    return isinstance(node, ast.Constant) and type(node.value) in (int, float) and node.value == v


def py_sites(src):
    tree = ast.parse(src)
    ctx = {}
    for node in ast.walk(tree):
        tag = None
        if isinstance(node, ast.Assert):
            tag, sub = 'assert', node.test
        elif isinstance(node, (ast.If, ast.While)):
            tag, sub = ('if' if isinstance(node, ast.If) else 'while'), node.test
        elif isinstance(node, ast.IfExp):
            tag, sub = 'ifexp', node.test
        elif isinstance(node, ast.Return) and node.value is not None:
            tag, sub = 'return', node.value
        elif isinstance(node, ast.comprehension):
            for c in node.ifs:
                for n in ast.walk(c):
                    ctx.setdefault(id(n), 'filter')
            continue
        if tag:
            for n in ast.walk(sub):
                ctx.setdefault(id(n), tag)
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare):
            operands = [node.left] + list(node.comparators)
            for i, op in enumerate(node.ops):
                s = PYOP.get(type(op))
                if s is None:
                    continue
                a, b = operands[i], operands[i + 1]
                out.append((node.lineno, ctx.get(id(node), 'expr'), s,
                            int(lit(a, 0) or lit(b, 0)), int(lit(a, 1) or lit(b, 1))))
    return out


C_CMT = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])\'', re.S)
C_OP = re.compile(r'(?<![<>=!&|+\-*/%^])(<=|>=|==|!=|<|>)(?![<>=])')


def c_sites(src):
    def blank(m):
        return re.sub(r'[^\n]', ' ', m.group(0))
    s = C_CMT.sub(blank, src)
    out = []
    for ln, line in enumerate(s.split('\n'), 1):
        if line.lstrip().startswith('#'):
            continue
        if re.search(r'\bassert\s*\(', line):
            ctx = 'assert'
        elif re.search(r'\bif\s*\(', line):
            ctx = 'if'
        elif re.search(r'\b(while|for)\s*\(', line):
            ctx = 'loop'
        elif re.search(r'\breturn\b', line):
            ctx = 'return'
        elif '?' in line:
            ctx = 'ternary'
        else:
            ctx = 'expr'
        for m in C_OP.finditer(line):
            op = m.group(1)
            # skip -> and shifts (handled by the lookarounds) and #include <...>
            left = line[:m.start()].rstrip()
            right = line[m.end():].lstrip()
            z = int(bool(re.match(r'0(?![.\dxX])', right)) or bool(re.search(r'(?<![\w.])0$', left)))
            o = int(bool(re.match(r'1(?![.\deE])', right)) or bool(re.search(r'(?<![\w.])1$', left)))
            out.append((ln, ctx, op, z, o))
    return out


def main(pd, px, tsv, outp):
    zs = {'proof-data': zipfile.ZipFile(pd), 'proof-extra': zipfile.ZipFile(px)}
    rows = list(csv.DictReader(open(tsv, encoding='utf-8'), delimiter='\t'))
    code = [r for r in rows if re.search(r'\.(py|c|h)$', r['path'])]
    n_files = n_sites = 0
    bad = []
    with open(outp, 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['arm', 'member', 'sha16', 'line', 'lang', 'context', 'op', 'kind', 'zero', 'one'])
        for r in code:
            data = zs[r['archive']].read(r['path'])
            h = hashlib.sha256(data).hexdigest()
            if h != r['sha256']:
                bad.append(r['path'])
                continue
            src = data.decode('utf-8', 'replace')
            if r['path'].endswith('.py'):
                lang = 'py'
                try:
                    sites = py_sites(src)
                except SyntaxError as e:
                    bad.append(r['path'] + ' (syntax %s)' % e.lineno)
                    continue
            else:
                lang = 'c'
                sites = c_sites(src)
            n_files += 1
            for ln, ctx, op, z, o in sorted(sites):
                n_sites += 1
                w.writerow([r['first_arm'], r['path'], h[:16], ln, lang, ctx, op, KIND[op], z, o])
    print('code members %d scanned %d, comparison sites %d, digest/syntax problems %d'
          % (len(code), n_files, n_sites, len(bad)))
    for b in bad:
        print('  problem:', b)
    return 1 if bad else 0


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))

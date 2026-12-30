"""Parse Yates TM-100492 Table 2 (joint locations) and Table 4 (weakened model 3, modes 1-4).

OCR text of the scanned report -> numbers.  Rows are rebuilt from word positions; tokens split by OCR are
re-joined; misread letters are mapped.  Every value that needed more than a trivial fix is reported.
"""
import re, json, sys
import fitz

PDF, OUT = sys.argv[1], sys.argv[2]
d = fitz.open(PDF)
DIG = {'O': '0', 'o': '0', 'I': '1', 'i': '1', 'l': '1', 'S': '5', 'B': '8', 'Z': '2', 'z': '2'}


def rows_of(page):
    rows = {}
    for w in page.get_text('words'):
        yc = (w[1] + w[3]) / 2
        key = next((k for k in rows if abs(k - yc) < 3.5), None)
        if key is None:
            key = yc
            rows[key] = []
        rows[key].append(w)
    return [sorted(rows[k], key=lambda w: w[0]) for k in sorted(rows)]


def num(tok):
    """Lenient parse of '-.123E+04'-like OCR token -> (value, fixed?)."""
    t = tok.strip().replace('•', '.').replace('°', '0')
    if re.fullmatch(r'[0Oo][.o°]?', t) or t in ('0.', '0o', 'O.'):
        return 0.0, False
    neg = t.startswith('-')
    body = t.lstrip('-').lstrip('.').lstrip(',')
    mant = ''
    k = 0
    while k < len(body) and len(mant) < 3:
        c = body[k]
        if c.isdigit():
            mant += c
        elif c in DIG:
            mant += DIG[c]
        elif c == '_':
            mant += '?'
        else:
            break
        k += 1
    # the 6-digit Table 2 form .219600E+01
    while k < len(body) and body[k].isdigit() and len(mant) < 6 and 'E' not in body[k:k + 1] and \
            re.match(r'\d+[^\d]', body[k:]) and len(re.match(r'\d+', body[k:]).group(0)) + len(mant) == 6:
        mant += body[k]
        k += 1
    rest = body[k:]
    m = re.search(r'(\d)\s*(\d)$', rest.replace('O', '0').replace('l', '1').replace('I', '1').replace('i', '1'))
    if len(mant) < 3 or not m:
        return None, True
    e = int(m.group(1) + m.group(2))
    mid = rest[:m.start()]
    sign = -1 if '-' in mid else 1
    if '?' in mant:
        return None, True
    v = (-1 if neg else 1) * float('0.' + mant) * 10 ** (sign * e)
    std = re.fullmatch(r'-?\.\d{3,6}E[+-]\d{2}', tok.strip())
    return v, not std


def parse_mode(pages):
    out, notes = {}, []
    order = []
    for pi in pages:
        for r in rows_of(d[pi]):
            toks = [w[4] for w in r if w[4] != '*']
            if not toks or r[0][1] < 130:
                continue
            if re.fullmatch(r'[\dIil]{1,3}', toks[0]) and r[0][0] < 185:
                j = int(''.join(DIG.get(c, c) for c in toks[0]))
                toks = toks[1:]
            elif re.match(r'^-?[.•]', toks[0]) and len(toks) >= 5 and r[0][0] > 185:
                j = None                                    # joint number lost by OCR
            else:
                continue
            merged = []
            for t in toks:
                if merged and (merged[-1] in ('-.', '-', '.', '•', '-•') or re.search(r'E[-+]?$', merged[-1])):
                    merged[-1] += t
                else:
                    merged.append(t)
            vals = []
            for t in merged:
                v, fixed = num(t)
                vals.append(v)
                if fixed:
                    notes.append((pi + 1, j, t, v))
            order.append((j, vals))
    # assign lost joint numbers from the neighbours
    for idx, (j, vals) in enumerate(order):
        if j is None:
            nxt = next((order[k][0] for k in range(idx + 1, len(order)) if order[k][0]), None)
            j = nxt - sum(1 for k in range(idx + 1, len(order)) if order[k][0] is None or order[k][0] < nxt)
            notes.append(('joint-number', j, 'assigned from row order', None))
        out[j] = vals
    return out, notes


res = {}
jt, nj = {}, []
for r in rows_of(d[7]):
    toks = [w[4] for w in r]
    if not toks or not re.fullmatch(r'[\dI]{1,3}', toks[0]):
        continue
    for g in ([toks[:4], toks[4:8]] if len(toks) >= 8 else [toks[:4]]):
        if len(g) < 4:
            continue
        j = int(g[0].replace('I', '1'))
        vals = []
        for t in g[1:]:
            v, fixed = num(t if t.startswith('.') or t.startswith('0') or t.startswith('-') else '.' + t)
            vals.append(v)
            if fixed:
                nj.append((j, t, v))
        jt[j] = vals
res['joints_in'] = jt
res['joint_notes'] = nj
for m, pages in zip([1, 2, 3, 4], [(20, 21), (22, 23), (24, 25), (26, 27)]):
    vals, notes = parse_mode(pages)
    res['mode%d' % m] = vals
    res['notes%d' % m] = notes
json.dump(res, open(OUT, 'w'), indent=0)
print('joints', len(jt), 'fixed', nj)
for m in range(1, 5):
    v = res['mode%d' % m]
    badlen = [j for j in v if len(v[j]) != 5 or any(x is None for x in v[j])]
    print('mode', m, 'n', len(v), 'missing', sorted(set(range(1, 122)) - set(v)), 'bad rows', badlen)
    for n in res['notes%d' % m]:
        print('   ', n)

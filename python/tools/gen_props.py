"""Generate Python Prop tables from the MATLAB +Inputs classdef property blocks."""
import re, sys, pathlib
import numpy as np

ENUMS = {p.stem for p in pathlib.Path('+InputEnums').glob('*.m')}

def eval_default(expr):
    e = expr.strip().rstrip(';').strip()
    if e.startswith('@'):
        return ('func', e)
    if (e.startswith("'") and e.endswith("'")) or (e.startswith('"') and e.endswith('"')):
        return ('str', e[1:-1])
    if e in ('true', 'false'):
        return ('bool', e == 'true')
    if e == 'NaN':
        return ('num', [float('nan')])
    if e == '[]':
        return ('num', [])
    py = e.replace('.*', '*').replace('./', '/').replace('^', '**')
    py = re.sub(r'\[([^\]]*)\]', lambda m: 'np.array([' + ','.join(m.group(1).split()) + '],dtype=float)', py)
    v = eval(py, {'np': np, 'NaN': float('nan'), 'pi': np.pi})
    return ('num', np.atleast_1d(np.asarray(v, dtype=float)).tolist())

def parse(fname):
    txt = pathlib.Path(fname).read_text()
    # first properties block with SetAccess=?Inputs.Input
    m = re.search(r'properties \(SetAccess=\?Inputs\.Input\)(.*?)\n    end', txt, re.S)
    block = m.group(1)
    # join continuation lines
    block = re.sub(r'\.\.\.[^\n]*\n\s*', ' ', block)
    props = []
    for line in block.splitlines():
        s = line.strip()
        if not s or s.startswith('%'):
            continue
        comment = ''
        # split comment (first % not inside quotes)
        code = s
        inq = False
        for ci, ch in enumerate(s):
            if ch == "'":
                inq = not inq
            elif ch == '%' and not inq:
                code = s[:ci].strip(); comment = s[ci+1:].strip()
                break
        if not code:
            continue
        mname = re.match(r'(\w+)\s*(.*)$', code)
        name, rest = mname.group(1), mname.group(2)
        size = None
        msz = re.match(r'(\([^)]*\))\s*(.*)$', rest)
        if msz:
            size, rest = msz.group(1).replace(' ', ''), msz.group(2)
        cls = None
        mc = re.match(r'([A-Za-z_][\w.]*)\s*(.*)$', rest)
        if mc and not rest.startswith('{') and not rest.startswith('='):
            cls, rest = mc.group(1), mc.group(2)
        validators = ''
        mv = re.match(r'(\{.*?\})\s*(.*)$', rest)
        if mv:
            validators, rest = mv.group(1), mv.group(2)
        default = None
        if rest.startswith('='):
            default = rest[1:].strip()
        props.append(dict(name=name, size=size, cls=cls, validators=validators, default=default, comment=comment))
    return props

def emit(props, varname):
    out = [f'{varname} = [']
    for p in props:
        cls = p['cls'] or ''
        size = p['size'] or ''
        vals = p['validators']
        if cls.startswith('InputEnums.'):
            en = cls.split('.')[1]
            kind = f'"enum", enum=E.{en}'
        elif cls == 'string':
            kind = '"string"'
        elif cls == 'logical':
            kind = '"logical"'
        elif cls == 'uint8':
            kind = '"uint8"'
        elif cls == 'function_handle':
            kind = '"func"'
        else:
            kind = '"double"'
        if 'mustBeScalarOrEmpty' in vals and not size:
            size = 'scalarOrEmpty'
        if not size:
            size = 'scalarOrEmpty' if kind == '"double"' else '(1,1)'
        if p['default'] is None:
            dflt = 'has_default=False'
        else:
            t, v = eval_default(p['default'])
            if kind.startswith('"enum"'):
                dflt = f'default=E.{cls.split(".")[1]}.{v}'
            elif t == 'func':
                dflt = f'default=MatlabFunction({v!r})'
            elif t == 'str':
                dflt = f'default={v!r}'
            elif t == 'bool':
                dflt = f'default={v}'
            else:
                if size in ('(1,1)', 'scalarOrEmpty') and len(v) == 1 and kind != '"uint8"':
                    dflt = f'default={v[0]!r}'
                elif kind == '"uint8"':
                    dflt = f'default={int(v[0])}'
                elif len(v) == 0:
                    dflt = 'default=np.zeros(0)'
                else:
                    dflt = f'default=np.array({v!r})'
            dflt = dflt.replace('nan', 'np.nan')
        out.append(f'    Prop("{p["name"]}", {kind}, {dflt}, size="{size}", desc={p["comment"]!r}),')
    out.append(']')
    return '\n'.join(out)

if __name__ == '__main__':
    for cls in sys.argv[1:]:
        props = parse(f'+Inputs/{cls}.m')
        print(f'# --- {cls} ---')
        print(emit(props, f'{cls.upper()}_PROPS'))
        print()

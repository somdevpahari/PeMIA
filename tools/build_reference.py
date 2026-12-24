"""Generate the PeMIA command and file references from this checkout."""
import ast
import sys
import argparse
from pathlib import Path
base = ROOT = Path(__file__).resolve().parents[1]
link = '..'
sys.path.insert(0, str(base/'src'))
from pemia.cli import build_parser
from pemia import __version__ as v
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("version", nargs="?", default=v, choices=[v])
parser.parse_args()
p = build_parser()
cmds=next(a.choices for a in p._actions if isinstance(a,argparse._SubParsersAction))
def clean(t):
    return ' '.join(str(t).split()).replace('|','&#124;')
lines=[f'# Command reference for {v}', '',
       'Generated from the release parser. Defaults apply to the parser before validation and profile-specific conversions. See the [current tutorial](tutorial.md) and [workflow](workflow.md).','',
       'Use `python -m pemia` from the matching source environment. The installed `pemia` entry point calls the same parser.','',
       '```text',p.format_help().rstrip(),'```','']
for name,c in cmds.items():
    lines.extend(['## '+name,'','```text',c.format_help().rstrip(),'```','','| Option | Type or action | Parser default | Accepted choices |','|---|---|---|---|'])
    for a in c._actions:
        if isinstance(a,argparse._HelpAction):continue
        t=a.type.__name__ if a.type else ('text' if a.nargs!=0 else 'flag')
        d='required' if a.required else str(a.default)
        lines.append('| `' + clean(', '.join(a.option_strings) or a.dest)+'` | '+clean(t)+' | `'+clean(d)+'` | '+clean(', '.join(map(str,a.choices)) if a.choices else '')+' |')
    lines.append('')
(ROOT/'docs'/f'cli-{v}.md').write_text('\n'.join(lines)+'\n')
out=[f'# File reference for {v}','','Each link opens the corresponding file. Function names are taken directly from its Python syntax tree. The test index follows the source index.','']
for group in ['src', 'tests', 'tools', 'standalone', 'selection', 'examples', '.']:
    out+=['## '+('Entry points and packaging' if group=='.' else group),'','| File | Responsibility | Public entry points or test cases |','|---|---|---|']
    paths=base.glob('*') if group=='.' else (base/group).rglob('*')
    for path in sorted(paths):
        is_list = group == 'examples' and path.name.endswith('.example.txt')
        if not is_list and path.suffix not in ('.py', '.json', '.sh', '.toml', '.args'):
            continue
        if path.name == 'local_roots.json':
            continue
        if not path.is_file() or path.suffix in ('.pyc','.pyo'): continue
        rel=path.relative_to(base).as_posix()
        doc='';names=[]
        if path.suffix=='.py':
            t=ast.parse(path.read_text());doc=(ast.get_docstring(t) or '').split('\n')[0]
            for f in t.body:
                if isinstance(f,(ast.FunctionDef,ast.ClassDef)) and not f.name.startswith('_'):
                    names.append(f.name)
            if group=='tests' or path.name.startswith('test_'):
                names=[f.name.removeprefix('test_') for f in ast.walk(t) if isinstance(f,ast.FunctionDef) and f.name.startswith('test_')]
        elif path.suffix=='.sh':
            doc='Run the PeMIA test suites'
        elif path.suffix=='.toml':
            doc='Build metadata, dependencies, CLI entry point'
        elif path.suffix=='.json':
            doc='Regression targets for an independent reference series'
        else:
            doc='Paired input list template' if is_list else 'Command template for external data'
        if not doc:
            doc=('Regression checks for '+path.stem.removeprefix('test_').replace('_',' ') if path.stem.startswith('test_') else 'Package initialization or entry point')
        out.append(f'| [{rel}]({link}/{rel}) | '+clean(doc)+' | '+', '.join('`'+clean(f)+'`' for f in names)+' |')
    out+=['']
(ROOT/'docs'/f'files-{v}.md').write_text('\n'.join(out)+'\n')

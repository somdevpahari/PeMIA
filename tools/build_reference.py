"""Generate release-specific CLI and file indexes from source. Run once per version in a fresh Python process."""
import ast,sys,argparse,inspect,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
v=sys.argv[1]
if v not in ('1.4.0','1.3.3','1.1.0'):
    raise SystemExit("Use 1.4.0, 1.3.3 or 1.1.0")
base=ROOT if v=='1.4.0' else ROOT/'production'/v
link='..' if v=='1.4.0' else f'../production/{v}'
sys.path.insert(0,str(base/'src'))
from a1_analysis.cli import build_parser
p=build_parser()
from a1_analysis import __version__
if v != __version__:
    raise RuntimeError('Incorrect package imported')
cmds=next(a.choices for a in p._actions if isinstance(a,argparse._SubParsersAction))
def clean(t):
    return ' '.join(str(t).split()).replace('|','&#124;')
lines=[f'# Command reference for {v}', '',
       'Generated from the release parser. Defaults apply to the parser before validation and profile-specific conversions. See the [current tutorial](tutorial.md) and [study guide](workflow.md). The recorded production options are in [production.json](production.json).','',
       'Use `python -m a1_analysis` from the matching source environment. The installed `a1` entry point calls the same parser.','',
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
for group in ['src','tests','tools','legacy','docs','examples','.']:
    if v=='1.4.0' and group not in ('src','tests','tools','legacy'):
        continue
    out+=['## '+('Entry points and packaging' if group=='.' else group),'','| File | Responsibility | Public entry points or test cases |','|---|---|---|']
    paths=base.glob('*') if group=='.' else (base/group).rglob('*')
    for path in sorted(paths):
        if v=='1.4.0' and (group not in ('src','tests','tools','legacy') or path.suffix not in ('.py','.json')):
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
        elif path.suffix=='.md':
            doc=path.read_text().splitlines()[0].strip('# ')
        elif path.suffix=='.toml':
            doc='Build metadata, dependencies, CLI entry point'
        elif path.suffix=='.json':
            doc='Regression targets for an independent reference series'
        else:
            doc='Example command arguments or file list'
        if not doc:
            doc=('Regression checks for '+path.stem.removeprefix('test_').replace('_',' ') if path.stem.startswith('test_') else 'Package initialization or entry point')
        out.append(f'| [{rel}]({link}/{rel}) | '+clean(doc)+' | '+', '.join('`'+clean(f)+'`' for f in names)+' |')
    out+=['']
(ROOT/'docs'/f'files-{v}.md').write_text('\n'.join(out)+'\n')

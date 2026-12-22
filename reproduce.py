"""Reproduce the calculations. Run 'python reproduce.py --help' for the stages."""
import argparse, os, sys, tempfile, subprocess, shutil, time, json, gzip
from pathlib import Path

ROOT=Path(__file__).resolve().parent
MODES={
 'rules':('section-4/symbolic',['recover','ward_identity']),
 'vertices':('section-4/four',['basis','constraints','joint --weights','odd','conversion']),
 'higher':('section-4/dimensions',['basis','currents','d2','forms','dualcheck']),
 'pivots':('section-4/dimensions',['solve']),
 'angles':('section-4/dimensions',['run']),
 'three':('appendix-c',['reconstruct','check_tables clean','check_interval']),
 'rebuild3':('appendix-c',['run generated']),
 'contacts':('appendix-b',['gram_relations --basis flat-contact-basis.json --output gram.json',
                           'gram3 --basis flat-contact-basis.json --output gram3.json',
                           'rank3 flat-contact-basis.json','selectbranch flat-contact-basis.json']),
 'odd3':('appendix-d/three',['currents','extra','curved','solve','old_columns','contacts3','validate']),
 'odd4':('appendix-d/four',['check_modes','check_vertices','check_ward_waves','check_ibp']),
 'oddcontacts':('appendix-d/contacts',['contacts','leading','realcheck']),
 'bounds':('section-5',['optimum','identities','ds','flat','table']),
 'appendix-e':('appendix-e',['optimal','gap','ds_intervals']),
 'figures':('section-5',['plot_unified_bounds','plot_flat_limit','plot_unified_limit']),
 'cross4':('section-4/four',['flat','curved']),
 'crossd':('section-4/symbolic',['alltests 33 PPPP PPPU PPPT PPUU PPVV PPVX PUUU PUVV PPUT PUPU PVPV PUPT PVPX PVUV'])}
GROUPS={'quick':['rules','vertices','higher','three'],
        'full':[m for m in MODES if not m.startswith('cross')],
        'extra':['cross4','crossd']}

def compare_tables(generated,clean,log):
    for fn in ['dimensionless.json','scalar-free.json','reduction.json','ds-example.json','matrix.csv.gz','flat.csv.gz']:
        def data(p):
            return gzip.decompress(p.read_bytes()) if fn.endswith('.gz') else json.loads(p.read_text('utf8'))
        if data(generated/fn)!=data(clean/fn):
            raise ArithmeticError('Rebuilt table differs from saved data: '+fn)
        print('MATCH',fn,file=log)

def run(name,dest,jobs):
    folder,cmds=MODES[name]
    saved=dest/name
    saved.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='grav-') as tmp, (saved/'run.log').open('w',encoding='utf8') as log:
        tmp=Path(tmp)
        work=tmp/'calc'
        shutil.copytree(ROOT/folder,work,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
        if name=='odd3':
            for f in ['waves.py','diagram.py','amplitude.py','assemble.py','flat.py',
                      'clean/matrix.csv.gz','clean/flat.csv.gz','clean/dimensionless.json']:
                shutil.copy2(ROOT/'appendix-c'/f,work/Path(f).name)
        env=dict(os.environ, PYTHONOPTIMIZE='0', PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',
                 OPENBLAS_NUM_THREADS='1',SYMPY_GROUND_TYPES='python',NWORK=str(jobs),
                 MPLCONFIGDIR=str(tmp/'mpl'),MPLBACKEND='Agg')
        try:
            for command in cmds:
                script,*args=command.split()
                print(name,command,flush=True)
                print('\n>>>',command,file=log,flush=True)
                proc=subprocess.run([sys.executable,'-B','-u',script+'.py',*args],cwd=work,env=env,
                                    stdout=log,stderr=subprocess.STDOUT)
                if proc.returncode!=0:
                    raise SystemExit(f'Failed at {command}. See {saved}/run.log')
            if name=='rebuild3':
                compare_tables(work/'generated',work/'clean',log)
            # Read the saved results only after the calculation has finished.
            if name in ('vertices','higher','pivots','three'):
                for p in sorted((ROOT/'reference'/name).glob('*.json')):
                    if json.loads(p.read_text('utf8'))!=json.loads((work/p.name).read_text('utf8')):
                        raise ArithmeticError('Different reference result for '+p.name)
                    print('MATCH',p.name,file=log)
            if name=='appendix-e':
                if (work/'ds-intervals.csv').read_text()!=(ROOT/'reference/appendix-e/ds-intervals.csv').read_text():
                    raise ArithmeticError('Different Figure 4 intervals')
            if name=='bounds':
                if (work/'table2.csv').read_text()!=(ROOT/'reference/bounds/table2.csv').read_text():
                    raise ArithmeticError('Different Table 2 entries')
        finally:
            for p in work.rglob('*'):
                if not p.is_file() or (ROOT/folder/p.relative_to(work)).exists():continue
                if p.suffix in ('.json','.md','.csv','.png','.pdf','.log','.txt','.gz'):
                    if name=='odd3' and p.name in ('matrix.csv.gz','flat.csv.gz','dimensionless.json'):continue
                    target=saved/p.relative_to(work)
                    target.parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(p,target)
        print('PASS',name,file=log)
    print('PASS',name,'(%d s)'%(time.monotonic()-start),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('steps',nargs='+',choices=list(GROUPS)+list(MODES))
    parser.add_argument('--out',type=Path,default=ROOT/'results')
    parser.add_argument('--jobs',type=int,default=4,help='worker count for Appendix C')
    a=parser.parse_args()
    if a.jobs<1:parser.error('--jobs must be positive')
    dest=a.out.resolve()
    if dest==ROOT or any((ROOT/f) in (dest,*dest.parents) for f,_ in MODES.values()):
        parser.error('Choose an output folder outside the calculation source folders')
    steps=list(dict.fromkeys(m for g in a.steps for m in GROUPS.get(g,[g])))
    print('Writing results to',dest,flush=True)
    for name in steps:run(name,dest,a.jobs)
    if 'vertices' in steps and 'higher' in steps:
        from inspect_rows import verify
        verify(dest)
    print('All requested stages passed.')


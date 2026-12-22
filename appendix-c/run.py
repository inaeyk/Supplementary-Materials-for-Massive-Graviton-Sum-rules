"""Run in the extracted directory. All intermediates are regenerated in a new directory."""
from pathlib import Path
import json,gzip,hashlib,sys,subprocess,shutil,platform,time,pickle
import sympy,numpy
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable Python assertions')
    root=Path(__file__).resolve().parent
    target=root/(sys.argv[1] if len(sys.argv)>1 else 'replay')
    if target.resolve().parent!=root:raise ValueError('use a new directory name in this folder')
    target.mkdir(exist_ok=False)
    shutil.copyfile(root/'flat_solution.json',target/'flat_solution.json')
    def start(name):
        with (target/(name+'.log')).open('wb') as o:
            return subprocess.Popen([sys.executable,'-B','-u',str(root/(name+'.py'))],stdout=o,stderr=subprocess.STDOUT,cwd=target)
    def finish(name,p):
        rc=p.wait()
        if rc:raise RuntimeError('Check '+name+'.log')
        print(name,'passed',round(time.monotonic()-t,1),flush=True)
    t=time.monotonic()
    print('Python',platform.python_version(),'SymPy',sympy.__version__,'NumPy',numpy.__version__,flush=True)
    for name in ['contacts','generate']:
        finish(name,start(name))
    boost=None
    for name in ['assemble','sanity','flat','eliminate','physical','curvature','conditions','ds_example']:
        if name=='sanity':boost=start('boost')
        finish(name,start(name))
    finish('boost',boost)
    for name in ['matrix','flat']:
        table=pickle.load((target/'work'/name).open('rb'))
        with (target/(name+'.csv.gz')).open('wb') as g:
            with gzip.GzipFile(fileobj=g,mode='wb',mtime=0) as stream:
                stream.write(b'polarizations,power,pole,harmonic,column,M_degree,X_degree,coefficient\n')
                for col,D in sorted(table.items()):
                    for key,v in sorted(D.items()):
                        if name=='matrix':h,n,k,j,m,x=key
                        else:(h,n,k,j),m=key;x=0
                        flags=''.join(map(str,h))
                        stream.write(f'{flags},{n},{k},{j},{col},{m},{x},{v}\n'.encode())
    for fn in ('dimensionless.json','reduction.json','scalar-free.json','ten-conditions.md','matrix.csv.gz','flat.csv.gz'):
        p=target/fn
        print(fn,hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    print('Finished',flush=True)

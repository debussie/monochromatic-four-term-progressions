#!/usr/bin/env python3
"""Rebuild the interval bound in a fresh directory. Only --fetch uses the network."""
import argparse, hashlib, os, platform, shutil, subprocess, sys, time
from pathlib import Path

REV = 'a5ce153b19e2e518b6b30b8480a8626f80a71eda'
URL = 'https://raw.githubusercontent.com/elcontemplador/erdos-1186-progressions/'+REV+'/four/'
FILES = {
    'weights.json': '16a49f7c19794200bfae1c66017be8ee6ec9748b68edb11674b85c0ea718a071',
    'transfers.json': '4c0c0df398a2068c2c71b1484569fd0e95232a25f776d6368e98cf820d6c1ce5',
}
PROGRAMS = ('words.cpp second.cpp gram.cpp area.py attack.py combine.py example.py matrix.py '
            'overlap.py plan.py residue.py second.py report.py').split()

def materialize(path, out):
    inputs = {}
    for name,digest in FILES.items():
        if path is None:
            import urllib.request
            with urllib.request.urlopen(URL+name,timeout=45) as r:
                content=r.read(1000000)
        else:
            content=(path/name).read_bytes()
        if hashlib.sha256(content).hexdigest()!=digest:
            raise SystemExit('Wrong SHA-256 for '+name)
        print('Verified',name,digest,flush=True)
        inputs[name]=content
    out.mkdir(parents=True,exist_ok=False)
    (out/'raw').mkdir()
    for name,data in inputs.items():
        (out/'raw'/('four-'+name)).write_bytes(data)
    for f in PROGRAMS:
        shutil.copyfile(Path(__file__).resolve().parent/'code'/f,out/f)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--inputs',type=Path,help='directory containing weights.json and transfers.json')
    group.add_argument('--fetch',action='store_true',help='download the two pinned public data files')
    ap.add_argument('--out',type=Path,required=True,help='new output directory')
    ap.add_argument('--example',action='store_true',help='only exhaust the sixteen-letter example')
    args=ap.parse_args()
    if args.out.exists():ap.error('choose a new output directory')
    out=args.out.resolve()
    start=time.monotonic()
    materialize(args.inputs,out)
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
             VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1')
    for k in ('PYTHONPATH','PYTHONOPTIMIZE','PYTHONSAFEPATH'):env.pop(k,None)
    def call(cmd,log,src=None):
        print('Running',*cmd,flush=True)
        with open(out/log,'xb') as output, open(out/src if src else os.devnull,'rb') as stream:
            subprocess.run(cmd,cwd=out,env=env,stdin=stream,stdout=output,check=True)
    def py(task,log,*rest):
        call([sys.executable,'-Bu',task+'.py',*rest],log)
    py('example','example.log')
    print((out/'example.log').read_text(),flush=True)
    if args.example:return
    if sys.byteorder!='little':raise SystemExit('The matrix data stream requires little endian.')
    import numpy
    cc=env.get('CXX','c++')
    print(sys.version,platform.system(),platform.machine(),'NumPy',numpy.__version__,flush=True)
    for name in ['words','second','gram']:
        extra=[] if name=='gram' else ['-ftrapv']
        call([cc,'-O3','-std=c++17','-Wall','-Wextra',*extra,name+'.cpp','-o',name],name+'.build')
    py('plan','jobs.in')
    call(['./words'],'minima.dat','jobs.in')
    py('area','area96.log','96')
    for m in ['2880','5760']:
        py('matrix','gram'+m+'.log',m)
        py('area','area'+m+'.log',m)
        py('combine','total'+m+'.log',m)
        print((out/('total'+m+'.log')).read_text().splitlines()[-1],flush=True)
    py('second','second.in')
    call(['./second'],'second.dat','second.in')
    py('second','second.log','check')
    for task in ['overlap','attack','residue','report']:
        py(task,task+'.log')
    for task in ['second','overlap','attack','report']:
        print((out/(task+'.log')).read_text(),flush=True)
    print('Checks passed in %.1f seconds.'%(time.monotonic()-start))
if __name__=='__main__':main()

"""Integrated Beta(2,2) global log-concavity verifier.

Analytic proofs are in the accompanying notes. This driver checks every
finite numerical input, including the original compact certificate.
"""
from pathlib import Path
import argparse,hashlib,json,os,sys,time,subprocess
if not __debug__:raise SystemExit('Enable assertions')
BASE=Path(__file__).resolve().parent
RIGHT=BASE.parent/'beta2_right_work'
parser=argparse.ArgumentParser(description=__doc__)
mode=parser.add_mutually_exclusive_group()
mode.add_argument('--fresh',action='store_true',help='Regenerate moments and all derived interval tables from source')
mode.add_argument('--rebuild-transforms',action='store_true',help='Retain the certified moment caches but regenerate every derived transform/table')
parser.add_argument('--show-plan',action='store_true',help='Print the selected cache policy and numerical stages without executing them')
args=parser.parse_args()
derived_names=['disk1000.pickle','wide_disk1000.pickle','left_disk2500.pickle',
 'low_disk2500.pickle','far_disk2500.pickle','left_grid.pickle',
 'low_positive_disk2500.pickle','right_disk2500.pickle','positive_grid.pickle',
 'positive_D_seed.pickle','positive_bounds.pickle','positive_bounds16.pickle']
moment_names=['moments1000.pickle','moments2500.pickle']
if args.show_plan:
    print('Cache policy:', 'regenerate every moment and transform' if args.fresh else
          'retain moments; regenerate all transforms' if args.rebuild_transforms else
          'check cached moment hashes; regenerate missing interval tables')
    print('Source directory:',BASE)
    print('Companion high-frequency directory:',RIGHT)
    print('Stages: left; original compact; positive finite; Wronskian scalars; high-frequency kernels and continuation')
    raise SystemExit(0)
if args.fresh or args.rebuild_transforms:
    for name in derived_names:(BASE/name).unlink(missing_ok=True)
    (RIGHT/'positive_disk2500.pickle').unlink(missing_ok=True)
if args.fresh:
    for name in moment_names:(BASE/name).unlink(missing_ok=True)
    (BASE/'moment_cache_local_manifest.json').unlink(missing_ok=True)
os.chdir(BASE)
log=open('beta2_global_output.txt','w')
def say(s):print(s,flush=True);log.write(s+'\n');log.flush()
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
reference=json.loads((BASE/'moment_cache_manifest.json').read_text())
localpath=BASE/'moment_cache_local_manifest.json'
local=json.loads(localpath.read_text()) if localpath.exists() else None
for name in moment_names:
    path=BASE/name
    if path.exists():
        found=digest(path)
        accepted=[reference['files'][name]['sha256']]
        if local is not None:accepted.append(local['files'][name]['sha256'])
        if found not in accepted:
            raise SystemExit('Moment cache hash mismatch for '+name+'; use --fresh to regenerate from source')
        say('Verified cached moment SHA256 '+name+' '+found)
def run(path):
    say('RUN '+str(path))
    p=subprocess.Popen([sys.executable,'-u',str(path)],cwd=BASE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    for line in p.stdout:say(line.rstrip())
    status=p.wait()
    if status:raise RuntimeError((str(path),status))
start=time.time()
run('run_beta2_left.py')
local={
 'description':'Moment tables generated or hash-checked by the global verifier',
 'moment_source_sha256':digest(BASE/'scripts/check_beta2.py'),
 'files':{name:{'sha256':digest(BASE/name),'bytes':(BASE/name).stat().st_size} for name in moment_names}}
localpath.write_text(json.dumps(local,indent=2)+'\n')
run('check_beta2_compact.py')
run('run_beta2_positive.py')
run('check_right_wronskian_constants.py')
if not (RIGHT/'positive_disk2500.pickle').exists():
    from disk import build
    build('moments2500.pickle',str(RIGHT/'positive_disk2500.pickle'),prec=10000,R=14,L=512,d='.25')
run(RIGHT/'high_kernel_constants.py')
run(RIGHT/'high_frequency.py')
say('ALL FINITE INPUTS FOR GLOBAL STRICT BETA2 LOG-CONCAVITY PASSED')
say('Elapsed seconds: '+str(time.time()-start))

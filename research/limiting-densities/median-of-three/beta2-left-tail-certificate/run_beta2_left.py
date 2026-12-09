"""Regenerate and verify the quantitative Beta(2,2) left-tail certificate.

Use Python with python-flint==0.9.0 and assertions enabled. Delete derived
*.pickle files to force regeneration of the expensive moment tables.
"""
import os,sys,time,pickle,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions; do not use python -O')
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,'scripts')
from disk import build
import check_beta2

log=open('beta2_left_output.txt','w')
def say(line):
    print(line,flush=True);log.write(line+'\n');log.flush()
def run(script):
    say('RUN '+script)
    process=subprocess.Popen([sys.executable,'-u',script],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    for line in process.stdout:say(line.rstrip())
    status=process.wait()
    if status:raise RuntimeError((script,status))

start=time.time()
for script in ['negative_bound.py','positive_bound.py']:run(script)
for n,prec in [(1000,10000),(2500,22000)]:
    path=f'moments{n}.pickle'
    if not Path(path).exists():
        say(f'Generating {n} moments at precision {prec}')
        vals=check_beta2.moments(n,prec)
        pickle.dump([(z.mid().man_exp(),z.rad().man_exp()) for z in vals],open(path,'wb'))
    else:say('Reusing generated '+path)
build('moments1000.pickle','disk1000.pickle')
run('negative_sharp.py')
build('moments1000.pickle','wide_disk1000.pickle',R=8,L=512,d='1.375')
run('negative_sharper.py')
for script in ['left_grid.py','left_ratio.py','left_constants.py','left_cert.py','left_overlap.py']:run(script)
say('ALL BETA2 LEFT-TAIL ASSERTIONS PASSED')
say('Elapsed seconds: '+str(time.time()-start))

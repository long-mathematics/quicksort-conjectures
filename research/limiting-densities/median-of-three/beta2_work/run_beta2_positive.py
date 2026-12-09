"""Verify finite right-side assertions. Analytic continuations are separate."""
import os,sys,time,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
os.chdir(Path(__file__).resolve().parent)
log=open('beta2_positive_output.txt','w')
def say(s):print(s,flush=True);log.write(s+'\n');log.flush()
def run(script):
    say('RUN '+script)
    p=subprocess.Popen([sys.executable,'-u',script],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    for line in p.stdout:say(line.rstrip())
    status=p.wait()
    if status:raise RuntimeError((script,status))
start=time.time()
for script in ['positive_bounds16.py','right_disk_bounds.py']:run(script)
if not Path('positive_grid.pickle').exists():run('positive_grid.py')
else:say('Reusing generated positive_grid.pickle')
for script in ['positive_cert.py','positive_D_seed.py','positive_inversion.py','positive_overlap.py']:run(script)
say('ALL FINITE BETA2 RIGHT ASSERTIONS PASSED; ANALYTIC CONTINUATIONS ARE SEPARATE')
say('Elapsed seconds: '+str(time.time()-start))

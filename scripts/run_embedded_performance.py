"""Sequential seed42 timing on one CPU; keep these files separate from 30-seed accuracy."""
from pathlib import Path
import subprocess,os,json
root=Path(__file__).resolve().parents[1];out=root/'results/embedded_estimators/performance';out.mkdir(parents=True,exist_ok=True)
programs=[f'bench_reduced_{n}_{h}_{b}' for n in (2,6) for h in (0,1) for b in (32,64)]+['bench_d3b_32','bench_d3b_64']
cpu=min(os.sched_getaffinity(0));records=[]
for repeat in range(3):
 folder=out/f'repeat_{repeat}';folder.mkdir(exist_ok=True)
 for name in programs:
  env=os.environ.copy();env['ESTIMATOR_SEEDS']='1'
  with (folder/f'{name}.log').open('w') as log:
   p=subprocess.run(['taskset','-c',str(cpu),str(root/'build/standalone'/name),str(root),str(root/'data/data_L_qawp_20261030.txt'),str(folder)],env=env,stdout=log,stderr=subprocess.STDOUT)
  records.append({'repeat':repeat,'program':name,'cpu':cpu,'returncode':p.returncode})
  (out/'jobs.json').write_text(json.dumps(records,indent=2));print(records[-1],flush=True)
  if p.returncode:raise SystemExit(p.returncode)

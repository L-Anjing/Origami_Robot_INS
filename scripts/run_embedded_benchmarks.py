"""Run the implemented GEO/FK baselines; never invent GYRO/FULL results.
A job uses one process pinned to a distinct performance core. Loading, noise and
calibration are outside estimator timing. Jobs share the host, so runtime is an
observed host distribution, not a hardware deadline guarantee.
"""
from pathlib import Path
import os,sys,json,subprocess,concurrent.futures,threading
root=Path(__file__).resolve().parents[1]
build=root/'build/standalone'
out=root/'results/embedded_estimators'
seeds=int(os.environ.get('ESTIMATOR_SEEDS','30'))
datasets={'original':root/'data/data_L_qawp_20261030.txt','combined_motion':out/'scenes/combined_motion.txt','fixed_translation':out/'scenes/fixed_translation.txt'}
programs=[f'bench_reduced_{count}_{hybrid}_{bits}' for count in (2,6) for hybrid in (0,1) for bits in (32,64)]+['bench_d3b_32','bench_d3b_64']
subprocess.run(['cmake','--build',str(build),'--target',*programs,'-j2'],check=True)
subprocess.run([str(build/'precision_study_f64'),'scenes',str(root),str(out)],check=True)
allowed=sorted(os.sched_getaffinity(0));cpus=[x for x in (0,2,4,6) if x in allowed]
if not cpus:cpus=allowed[:1]
workers=min(4,len(cpus))
jobs=[(scene,data,program) for scene,data in datasets.items() for program in programs]
(out/'logs').mkdir(parents=True,exist_ok=True)
results=[]
(out/'benchmark_jobs.json').write_text(json.dumps({'workers':workers,'jobs':[]}))
def run(job):
 scene,data,program=job
 index=int(threading.current_thread().name.rsplit('_',1)[1]);cpu=cpus[index%len(cpus)]
 folder=out/scene;folder.mkdir(exist_ok=True)
 env=os.environ.copy();env['ESTIMATOR_SEEDS']=str(seeds)
 with (out/'logs'/f'{scene}_{program}.log').open('w') as log:
  p=subprocess.run(['taskset','-c',str(cpu),str(build/program),str(root),str(data),str(folder)],env=env,stdout=log,stderr=subprocess.STDOUT)
 return {'scene':scene,'program':program,'cpu':cpu,'seeds':seeds,'returncode':p.returncode}
with concurrent.futures.ThreadPoolExecutor(max_workers=workers,thread_name_prefix='bench') as pool:
 for future in concurrent.futures.as_completed([pool.submit(run,j) for j in jobs]):
  result=future.result();results.append(result)
  (out/'benchmark_jobs.json').write_text(json.dumps({'workers':workers,'jobs':results},indent=2))
  print(result,flush=True)
if any(r['returncode'] for r in results):sys.exit(1)

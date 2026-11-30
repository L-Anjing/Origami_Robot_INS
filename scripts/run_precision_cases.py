"""Seed42 precision/diagnostic cases; full-noise 30-seed statistics are separate."""
from pathlib import Path
import os,subprocess,json,sys
root=Path(__file__).resolve().parents[1];out=root/'results/embedded_estimators';build=root/'build/standalone'
base_env=os.environ.copy();base_env['PRECISION_SEED_COUNT']='1'
records=[]
cpu=8 if 8 in os.sched_getaffinity(0) else min(os.sched_getaffinity(0))
def run(bits,mode,inputs,output,noise,backend,data=None):
 output.mkdir(parents=True,exist_ok=True)
 env=base_env.copy();env.update(PRECISION_OUTPUT=str(output),PRECISION_NOISE=noise,PRECISION_BACKEND=backend)
 cmd=['taskset','-c',str(cpu),str(build/f'precision_study_f{bits}'),mode,str(root),str(inputs)]
 if mode=='prepare':cmd.append(str(data or root/'data/data_L_qawp_20261030.txt'))
 with (output/f'{mode}_{bits}.log').open('w') as f:p=subprocess.run(cmd,env=env,stdout=f,stderr=subprocess.STDOUT)
 return p.returncode
for noise in ['full','none','white','fixed_bias']:
 inputs=out/'numeric'/f'original_{noise}';inputs.mkdir(parents=True,exist_ok=True)
 code=run(64,'prepare',inputs,inputs,noise,'legacy')
 if code:raise RuntimeError(f'prepare failed: {noise}')
 for bits,backend in [(64,'legacy'),(32,'square_root')]:
  dest=inputs/f'f{bits}';code=run(bits,'run',inputs,dest,noise,backend)
  records.append({'noise':noise,'precision':bits,'returncode':code})
  print(records[-1],flush=True)
  (out/'numeric/seed42_jobs.json').write_text(json.dumps(records,indent=2))
# Ideal dynamic data uses the existing interval-equivalent generator, separately
# from the original record's known multi-node discretization inconsistency.
for scene in ['combined_motion','fixed_translation']:
 data=out/'scenes'/f'{scene}.txt'
 inputs=out/'numeric'/f'{scene}_none';inputs.mkdir(parents=True,exist_ok=True)
 if run(64,'prepare',inputs,inputs,'none','legacy',data):raise RuntimeError(f'prepare failed: {scene}')
 for bits,backend in [(64,'legacy'),(32,'square_root')]:
  code=run(bits,'run',inputs,inputs/f'f{bits}','none',backend)
  records.append({'scene':scene,'noise':'none','precision':bits,'returncode':code})
  print(records[-1],flush=True)
  (out/'numeric/seed42_jobs.json').write_text(json.dumps(records,indent=2))
  if code:raise RuntimeError(f'ideal case failed: {scene}/{bits}')
# Reproduce P-form failure with the current stable SO(3) primitive, separately
# from the preserved Phase-0 failure logs that used the original primitive.
dest=out/'diagnostics/legacy_current_so3'
code=run(32,'run',out/'numeric/original_full',dest,'full','legacy')
records.append({'noise':'full','precision':32,'backend':'legacy','returncode':code,'expected_failure':True})
(out/'numeric/seed42_jobs.json').write_text(json.dumps(records,indent=2))
if any(r['returncode'] for r in records if not r.get('expected_failure')):raise SystemExit(1)

subprocess.run([sys.executable,str(root/'scripts/compare_precision_snapshots.py'),str(out/'numeric/original_full/f64'),str(out/'numeric/original_full/f32'),str(out/'diagnostics/state_cov_difference.csv')],env=dict(os.environ,OPENBLAS_NUM_THREADS='1'),check=True)

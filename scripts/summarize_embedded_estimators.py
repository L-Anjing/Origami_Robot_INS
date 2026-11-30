"""Validate completed experiments and export the requested three main figures."""
from pathlib import Path
import csv,json,math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1];out=root/'results/embedded_estimators'
scenes=['original','combined_motion','fixed_translation']
algorithms=['D3b-90','H69-GEO','M55-FK','PAIR30-GEO','PAIR23-FK']
def read(path):
 with path.open() as f:return list(csv.DictReader(f))
def number(v):
 if v in ('null','',None):return None
 x=float(v);return x if math.isfinite(x) else None
def write(path,rows,fields=None):
 if fields is None:fields=list(dict.fromkeys(k for r in rows for k in r))
 with path.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
jobs=json.loads((out/'benchmark_jobs.json').read_text())
assert len(jobs['jobs'])==30 and not any(x['returncode'] for x in jobs['jobs'])
perfjobs=json.loads((out/'performance/jobs.json').read_text())
assert len(perfjobs)==30 and not any(x['returncode'] for x in perfjobs)
records=[];groups={};aggregates=[];numeric=[];memory=[]
for scene in scenes:
 for algorithm in algorithms:
  for bits in (32,64):
   rows=read(out/scene/f'{algorithm}_{bits}.csv')
   assert len(rows)==30 and [int(r['seed']) for r in rows]==list(range(42,72))
   assert all(r['passed']=='1' and r['numeric_failures']=='0' and r['nonfinite_states']=='0' for r in rows)
   assert all(float(r['factor_min_eigenvalue'])>-1e-8 for r in rows)
   groups[scene,algorithm,bits]=rows
   for r in rows:
    records.append({'scene':scene,'algorithm':algorithm,'precision_bits':bits,'source':'new_fixed_core',**{k:number(v) for k,v in r.items()}})
    numeric.append({'scene':scene,'algorithm':algorithm,'precision_bits':bits,'seed':int(r['seed']),'final_factor_min_eigenvalue':float(r['factor_min_eigenvalue']),'final_reconstructed_min_eigenvalue':float(r['reconstructed_min_eigenvalue']),'final_symmetry_error':float(r['symmetry_error']),'nonfinite_states':int(r['nonfinite_states']),'decomposition_or_propagation_failures':int(r['numeric_failures']),'passed':True})
   a={'scene':scene,'algorithm':algorithm,'precision_bits':bits,'runs':30,'dimension':int(rows[0]['dimension'])}
   for field in ['ate_m','rpe_1s_m','relative_position_rmse_m','attitude_rmse_rad','joint_rmse_rad','final_error_m','mean_us']:
    values=np.array([float(r[field]) for r in rows]);a[field+'_mean']=float(values.mean());a[field+'_sd']=float(values.std(ddof=1))
   a['observed_worst_us']=max(float(r['worst_us']) for r in rows)
   seed=rows[0]
   m={k:int(seed[k]) for k in ['object_bytes','covariance_bytes','observed_stack_bytes','observed_working_bytes','malloc_calls_in_step']}
   assert m['malloc_calls_in_step']==0
   memory.append({'scene':scene,'algorithm':algorithm,'precision_bits':bits,**m,'stack_workload':'seed42 full trajectory; includes pthread overhead','timing_protocol':'four pinned jobs; accuracy MC','mean_us':a['mean_us_mean'],'observed_worst_us':a['observed_worst_us']})
   if scene=='original':
    perf=[read(out/'performance'/f'repeat_{i}'/f'{algorithm}_{bits}.csv')[0] for i in range(3)]
    assert all(p['passed']=='1' and p['numeric_failures']=='0' for p in perf)
    a['single_cpu_median_us']=float(np.median([float(p['mean_us']) for p in perf]));a['single_cpu_worst_us']=max(float(p['worst_us']) for p in perf)
    a['observed_working_bytes']=max([m['observed_working_bytes']]+[int(p['observed_working_bytes']) for p in perf])
    memory.append({'scene':scene,'algorithm':algorithm,'precision_bits':bits,**{k:max(int(p[k]) for p in perf) for k in m},'stack_workload':'seed42 full trajectory; max of three repeats','timing_protocol':'one CPU sequential; median of 3','mean_us':a['single_cpu_median_us'],'observed_worst_us':a['single_cpu_worst_us']})
   aggregates.append(a)
# Valid old accuracy evidence is reused only after per-seed D3b parity is checked.
old=read(root/'results/diagnostics/calibration_navigation.csv')
old=[r for r in old if r['noise']=='full' and r['duration_s']=='2.0' and r['strategy']=='陀螺与加速度标定' and r['oracle_debug_only']=='false']
reference={int(r['seed']):r for r in old if r['method']=='铰链位置与轴约束'}
parity=max(abs(float(r['ate_m'])-float(reference[int(r['seed'])]['ate_m'])) for r in groups['original','D3b-90',64])
assert parity<1e-7
for chinese,algorithm in [('单IMU积分','D0'),('多IMU均值融合','D1')]:
 selected=[r for r in old if r['method']==chinese];assert len(selected)==30
 for r in selected:records.append({'scene':'original','algorithm':algorithm,'precision_bits':64,'source':'reused_calibration_navigation.csv','seed':int(r['seed']),'imu_count':1 if algorithm=='D0' else 6,'dimension':None,'ate_m':float(r['ate_m']),'rpe_1s_m':float(r['rpe_m']),'final_error_m':float(r['final_error_m']),'passed':1})
# M55-FK is a genuine root-only baseline, not a claimed six-IMU observation update.
d0={int(r['seed']):float(r['ate_m']) for r in old if r['method']=='单IMU积分'}
root_parity=max(abs(float(r['ate_m'])-d0[int(r['seed'])]) for r in groups['original','M55-FK',64])
assert root_parity<1e-8
pairs=[]
for scene in scenes:
 for algorithm in algorithms:
  a,b=groups[scene,algorithm,32],groups[scene,algorithm,64]
  row={'scene':scene,'algorithm':algorithm}
  for key in ['ate_m','rpe_1s_m','relative_position_rmse_m','final_error_m','attitude_rmse_rad','joint_rmse_rad']:
   delta=np.array([float(x[key])-float(y[key]) for x,y in zip(a,b)]);row[key+'_max_abs_f32_f64_delta']=float(np.max(np.abs(delta)));row[key+'_mean_signed_f32_f64_delta']=float(delta.mean())
  pairs.append(row)
write(out/'accuracy_metrics.csv',records)
write(out/'numeric_stability.csv',numeric)
write(out/'runtime_memory.csv',memory)
write(out/'h69_results.csv',[r for r in records if r['algorithm']=='H69-GEO'])
write(out/'m55_results.csv',[r for r in records if r['algorithm']=='M55-FK'])
write(out/'two_imu_results.csv',[r for r in records if r['algorithm'].startswith('PAIR')])
write(out/'precision_comparison.csv',pairs)
write(out/'aggregate_metrics.csv',aggregates)
summary={'overall_status':'partial: inertial GYRO/FULL stages are not implemented','date':'2026-11-25','new_monte_carlo_runs':len(numeric),'reused_reference_runs':60,'seeds':list(range(42,72)),'sample_rate_hz':1000,'geometry_rate_hz':100,'static_prefix_s':5,'calibration_suffix_s':2,'dynamic_samples':10864,'data_truth_used_for':'evaluation only; no state correction','implemented':['D3b-90 fixed-memory reference','H69-GEO','M55-FK','PAIR30-GEO','PAIR23-FK'],'not_implemented':{'H69-GYRO':'Joint propagation/measurement noise conditioning not implemented or T13-validated','H69-FULL':'Also needs rank-aware angular/joint acceleration nuisance elimination','M55-GYRO':'Joint six-gyro input uncertainty and state/noise cross-covariance not implemented or T13-validated','M55-FULL':'Also needs rank-aware six-accelerometer nuisance elimination'},'numeric_backend':'fixed-capacity square root, normalized units, common/difference translation/velocity; QR Joseph; no jitter or covariance clipping','jitter_count':0,'all_new_runs_passed':True,'max_paired_ate_delta_m':max(r['ate_m_max_abs_f32_f64_delta'] for r in pairs),'original_double_d3b_regression_max_ate_delta_m':parity,'original_double_m55_fk_d0_max_ate_delta_m':root_parity,'memory_scope':'host sizeof full estimator plus seed42 written-stack watermark including pthread overhead; not a formal WCET/stack proof or MCU linker map','velocity_covariance_scope':'state Jacobian contribution; current IMU white noise and state/input cross terms not yet included','aggregates':aggregates,'paired_precision':pairs}
# Keep the seed42 diagnostic evidence reproducible alongside the Monte Carlo report.
noise_cases=[]
for scene,noise in [('original',n) for n in ('full','none','white','fixed_bias')]+[(s,'none') for s in ('combined_motion','fixed_translation')]:
 base=out/'numeric'/f'{scene}_{noise}'
 a=read(base/'f64/metrics_64.csv')[0];b=read(base/'f32/metrics_32.csv')[0]
 noise_cases.append({'scene':scene,'noise':noise,'seed':42,'f64_ate_m':float(a['ate_m']),'f32_ate_m':float(b['ate_m']),'ate_absolute_difference_m':abs(float(a['ate_m'])-float(b['ate_m'])),'rpe_absolute_difference_m':abs(float(a['rpe_m'])-float(b['rpe_m'])),'float32_factor_min_eigenvalue':float(b['factor_min_eigenvalue']),'float32_gate_solver_failures':int(b['gate_solver_failures'])})
write(out/'diagnostics/seed42_noise_precision.csv',noise_cases)
summary['seed42_noise_precision']=noise_cases
summary['test_coverage']=json.loads((out/'test_coverage.json').read_text())
summary['test_logs']=['logs/ctest_native.log','logs/ctest_sanitizers.log']
(out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False))
# Exactly three primary figures. No unimplemented FULL curves are manufactured.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
colors={'D3b-90':'#2479b5','H69-GEO':'#df8b26','M55-FK':'#299d8f','PAIR30-GEO':'#2479b5','PAIR23-FK':'#299d8f'}
def trajectory(algorithm):return read(out/'original'/f'{algorithm}_64_trajectory.csv')
fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
for ax,names,title in [(axes[0],algorithms[:3],'Six IMUs'),(axes[1],algorithms[3:],'Two IMUs: 30 vs 23 states')]:
 truth=trajectory(names[0]);ax.plot([float(r['truth_x']) for r in truth],[float(r['truth_y']) for r in truth],color='black',lw=1.2,label='Truth')
 for name in names:
  r=trajectory(name);ax.plot([float(x['x']) for x in r],[float(x['y']) for x in r],label=name,color=colors[name])
 ax.set(xlabel='World X (m)',ylabel='World Y (m)',title=title);ax.axis('equal');ax.legend(fontsize=8)
fig.suptitle('GEO/FK baselines, float64 | original full noise, seed42, 2 s calibration')
fig.savefig(out/'traj.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
for ax,names,title in [(axes[0],algorithms[:3],'Six IMUs'),(axes[1],algorithms[3:],'Two IMUs')]:
 for name in names:
  r=trajectory(name);ax.plot([float(x['time']) for x in r],[100*float(x['error_m']) for x in r],label=name,color=colors[name])
 ax.set(xlabel='Time (s)',ylabel='S0 position error (cm)',title=title);ax.legend(fontsize=8)
fig.suptitle('Float64, original full noise, seed42 | GYRO/FULL stages are not implemented')
fig.savefig(out/'error.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
for ax,names,title in [(axes[0],algorithms[:3],'Six IMUs'),(axes[1],algorithms[3:],'Two IMUs')]:
 for name in names:
  a=next(x for x in aggregates if x['scene']=='original' and x['algorithm']==name and x['precision_bits']==32)
  ram=a['observed_working_bytes']/1024;ate=a['ate_m_mean']*100
  ax.errorbar(ram,ate,yerr=a['ate_m_sd']*100,fmt='o',capsize=4,color=colors[name]);ax.annotate(f"{name}\n{a['single_cpu_median_us']:.1f} us/sample",(ram,ate),xytext=((-8,6) if name in ('D3b-90','PAIR30-GEO') else (6,6)),ha=('right' if name in ('D3b-90','PAIR30-GEO') else 'left'),textcoords='offset points',fontsize=8)
 ax.set(xlabel='Object + observed workload stack (KiB)',ylabel='S0 ATE (cm), mean +/- seed SD',title=title);ax.margins(x=.35,y=.25)
fig.suptitle('Float32 accuracy vs actual host footprint | time: median of 3 single-CPU runs')
fig.savefig(out/'accuracy_vs_cost.png',dpi=180);plt.close(fig)
print('Validated new runs:',len(numeric),'max paired ATE difference:',summary['max_paired_ate_delta_m'])
for a in aggregates:
 if a['scene']=='original' and a['precision_bits']==32:print(a['algorithm'],a['ate_m_mean'],a['single_cpu_median_us'],a['observed_working_bytes']/1024)

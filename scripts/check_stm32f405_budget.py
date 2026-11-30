"""Static lower bound only: excludes temporaries, JSON, stack and I/O buffers."""
import json
from pathlib import Path
root = Path(__file__).resolve().parents[1]
p = json.loads((root/'config/stm32f405_benchmark_profile.json').read_text())
print('STM32F405: SRAM 128 KiB + CCM 64 KiB (separate banks)')
print('1000 Hz sample budget:',p['cpu_hz']//p['imu_rate_hz'],'cycles')
print('100 Hz condition: 10*C_propagate + C_update + C_IO <=',p['cpu_hz']//p['constraint_rate_hz'],'cycles')
print('N,dimension,P_f32_KiB,persistent_matrix_lower_bound_f32_KiB,persistent_matrix_lower_bound_f64_KiB')
for n in range(1,7):
    d=15*n
    # Global P, phi, Q; per-node P, transition, Q, noise mapping, noise variance, injection.
    scalars=3*d*d+n*(3*15*15+15*12+12+15)
    print(f'{n},{d},{d*d*4/1024:.2f},{scalars*4/1024:.2f},{scalars*8/1024:.2f}')

"""Recompute the CSV output numerically without importing model.py."""
import csv
import math
from pathlib import Path
from scipy.constants import e, hbar, m_e, epsilon_0
from scipy.integrate import quad

root = Path(__file__).resolve().parent
thick = 4*35/3.9
cases = [
    [(4,3.9,3.5)],
    [(thick,35,1.5)],
    [(1,3.9,3.5),(thick,35,1.5)],
    [(1,3.9,3.5),(3*35/3.9,35,1.5)],
]

def integrate(stack, voltage):
    impedances = [d*1e-9/(k*epsilon_0) for d,k,phi in stack]
    ca = 1/sum(impedances)
    eot = epsilon_0*3.9/ca*1e9
    drops = [voltage*r/sum(impedances) for r in impedances]
    v0, log10 = 0., 0.
    for (d,k,phi),dv in zip(stack,drops):
        # The assumed 0.5 m_e gives 2*m* = m_e.
        def integrand(t):
            return 2*d*1e-9*math.sqrt(m_e*e*max(phi-v0-dv*t,0))/hbar/math.log(10)
        boundary = (phi-v0)/dv if dv else -1
        val,_ = quad(integrand,0,1,epsabs=1e-10,epsrel=1e-10,
                       points=[boundary] if 0<boundary<1 else None)
        log10 -= val
        v0 += dv
    return ca,eot,log10

with (root/'results/structure_comparison.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows)==len(cases)
for row,stack in zip(rows,cases):
    ca,eot,log10 = integrate(stack,1.6)
    expected = [sum(x[0] for x in stack),eot,ca,ca*1000,log10]
    fields = ['total_nm','eot_nm','C_per_area_F_m2','C_at_1um2_fF','log10_WKB_at_1p6V']
    for key,value in zip(fields,expected):
        assert math.isclose(float(row[key]),value,rel_tol=1e-9,abs_tol=1e-9)
    print(f"{row['structure']}: EOT={eot:.4f} nm; C/A={ca:.9f} F/m²; log10(T)={log10:.7f}")
error,count = 0.,0
with (root/'results/voltage_sweep.csv').open() as f:
    reader = csv.reader(f); header = next(reader)
    assert len(header)==5
    for line in reader:
        assert len(line)==5
        v=float(line[0])
        for stack,answer in zip(cases,line[1:]):
            log10=integrate(stack,v)[2]
            error=max(error,abs(log10-float(answer)))
            count+=1
assert count==604 and error<1e-9
print(f'Validated {count} sweep values. Maximum absolute log10 error: {error:.3g}')
print('Numerical consistency verified. No experimental validation is implied.')

import numpy as np
from math import log
h,Om=0.6751,0.3121; OL=1-Om
def age(z): H0=h*100/977.8; return 2/(3*H0*np.sqrt(OL))*np.arcsinh(np.sqrt(OL/Om)*(1+z)**-1.5)   # Gyr
mgas={11:1.98e5,12:2.48e4,13:3.1e3,14:3.88e2,15:48.5}                 # Msun/h
fine={12:571760,13:4426088}; fine[14]=fine[13]*8; fine[15]=fine[13]*64; coarse={12:477730,13:856050,14:1.0e6,15:1.0e6}
tasks={12:32,13:128,14:512,15:2048}
tstep={12:0.14,13:0.17,14:0.30,15:0.5}      # s per short step: box 0.137 s at 66k elements/task; larger values are guesses
dt_box,m_box=0.0072,9.52e3                   # Myr, Msun
dmo={12:19,13:244,14:3000,15:3.7e4}          # core-h to z=0; 12,13 measured
tSF=age(20)
for L in (12,13,14,15):
    m=mgas[L]/h; el=2*(fine[L]+coarse[L])
    dt_sn=dt_box*(m/m_box)**(5/6)
    print(f"L{L}: cell {m:.3g} Msun, elements {el/1e6:.3g}M, per task {el/tasks[L]/1e3:.0f}k, SN-precursor step {dt_sn*1e6:.3g} yr")
    for z in (6,4,0):
        t=(age(z)-tSF)*1e3
        for label,dt in (('cap 0.01',min(dt_sn,0.0072)),('cap >= precursor',dt_sn)):
            n=t/dt; ch=n*tstep[L]*tasks[L]/3600
            frac={6:0.35,4:0.45,0:1}[z]
            print(f"   z={z} {label:17s} short steps {n:.2g}  short-step cost {ch:.3g} core-h ({n*tstep[L]/3600:.3g} h)  + gravity/ordinary ~{5*dmo[L]*frac:.2g}")
print('ages',[round(age(z),3) for z in (20,12,9,6,4,0)])
print('box rate core-h per Gyr', 5389*64/3600/(age(9)-age(12)))

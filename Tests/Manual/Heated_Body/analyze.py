#!/usr/bin/env python3
#-------------------------------------------------------------------------------
#  Post-processing of the heated body case
#
#  Usage:  python3 analyze.py <problem_name> [t_start]
#
#  Reads:
#    <name>-nu.dat               surface averaged Nu(t) (End_Of_Time_Step)
#    <name>-monit.001            velocities at monitoring point 1
#    <name>-nu-local-ts*.dat     local Nu(theta) (Save_Results)
#
#  Prints time averaged Nusselt number, its fluctuation and Strouhal number
#  and saves <name>-nu-history.png and <name>-nu-local.png.  Averages are
#  taken over t >= t_start (default: second half of the simulation).
#-------------------------------------------------------------------------------
import glob, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

name    = sys.argv[1] if len(sys.argv) > 1 else 'cylinder'
DT      = 0.004   # time step from the control file
D       = 1.0     # characteristic length
U       = 1.0     # free stream velocity

#-----------------------------------
#   Surface averaged Nu over time
#-----------------------------------
nu   = np.loadtxt(name + '-nu.dat', comments='#')
time = nu[:,1]
nu_t = nu[:,2]

t_start = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5 * time[-1]
sel     = time >= t_start

nu_mean = nu_t[sel].mean()
nu_rms  = nu_t[sel].std()

#----------------------------------------------------
#   Shedding frequency from v at monitoring point 1
#----------------------------------------------------
mon = np.loadtxt(name + '-monit.001', comments='#')
t_m = mon[:,0] * DT
v_m = mon[:,2]
s_m = t_m >= t_start
v   = v_m[s_m] - v_m[s_m].mean()
f   = np.fft.rfftfreq(len(v), DT)
amp = np.abs(np.fft.rfft(v * np.hanning(len(v))))
f_shed = f[np.argmax(amp[1:]) + 1]
st     = f_shed * D / U

print('#-----------------------------------------------')
print('# Body                  : %s' % name)
print('# Averaging from t      : %.1f to %.1f' % (t_start, time[-1]))
print('# Mean Nusselt number   : %.3f' % nu_mean)
print('# Nu fluctuation (rms)  : %.4f' % nu_rms)
print('# Strouhal number       : %.4f' % st)
print('# Mean h (dimensional)  : h = Nu * lambda / D')
print('#-----------------------------------------------')

plt.figure(figsize=(7, 3.5))
plt.plot(time, nu_t, lw=0.8)
plt.axvspan(t_start, time[-1], color='0.9', zorder=0)
plt.axhline(nu_mean, ls='--', lw=0.8, color='k')
plt.ylim(0.0, 2.0 * nu_mean)
plt.xlabel('t U / D')
plt.ylabel('Nu (surface average)')
plt.title('%s: mean Nu = %.2f, St = %.3f' % (name, nu_mean, st))
plt.tight_layout()
plt.savefig(name + '-nu-history.png', dpi=150)

#--------------------------------------------------
#   Local Nu(theta), averaged over saved samples
#--------------------------------------------------
files = []
for fn in glob.glob(name + '-nu-local-ts*.dat'):
    ts = int(re.search(r'ts(\d+)', fn).group(1))
    if ts * DT >= t_start:
        files.append(fn)

if files:
    data  = [np.loadtxt(fn, comments='#') for fn in sorted(files)]
    n     = min(len(d) for d in data)
    theta = data[0][:n,0]
    nu_l  = np.mean([d[:n,1] for d in data], axis=0)

    # Fold upper (theta > 0) and lower (theta < 0) sides together
    order = np.argsort(np.abs(theta))
    plt.figure(figsize=(6, 3.5))
    plt.plot(np.abs(theta)[order], nu_l[order], 'o', ms=3)
    plt.xlabel('theta [deg] from front stagnation point')
    plt.ylabel('local Nu')
    plt.title('%s: local Nu, average of %d samples' % (name, len(files)))
    plt.xlim(0, 180)
    plt.tight_layout()
    plt.savefig(name + '-nu-local.png', dpi=150)

    np.savetxt(name + '-nu-local-mean.dat', np.c_[theta, nu_l],
               header='1:theta [deg]  2:Nu_local (time averaged)')

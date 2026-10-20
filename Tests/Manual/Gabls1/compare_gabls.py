"""Compare T-Flows GABLS1 runs with DALES reference (last-hour averages).

Usage: python3 compare_gabls.py dales_dir out.png run_dir[:label] ...

  dales_dir  DALES GABLS1 results with profiles.001.nc and tmser.001.nc
             (e.g. ~/dales/cases/gabls1/results_3.2.0)
  out.png    profiles averaged over 8-9 h; time series of u*, w't' and h
             go to out_time.png
  run_dir    T-Flows run directory with gabls-surface.dat and
             gabls-ts*-prof.dat (written by User_Mod of this case)

Prints a table of surface values.  Needs numpy, scipy and matplotlib."""
import sys, glob, numpy as np
from scipy.io import netcdf_file
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

dales, out, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
t0, t1 = 8*3600, 9*3600

# DALES reference
g = netcdf_file(dales + '/profiles.001.nc', 'r', mmap=False)
tt = g.variables['time'][:]; sel = (tt > t0) & (tt <= t1)
zt = g.variables['zt'][:]; zm = g.variables['zm'][:]
D = {k: g.variables[k][:][sel].mean(axis=0) for k in ['u','v','thl','uwt','vwt','wtlt']}
f = netcdf_file(dales + '/tmser.001.nc', 'r', mmap=False)
td = f.variables['time'][:]
ref = dict(ustar=f.variables['ustar'][:][-1], wt=f.variables['wtheta'][:][-1],
           zi=f.variables['zi'][:][-1], ts=f.variables['thlskin'][:][-1])
print(f"{'case':14s} {'u* [m/s]':>9s} {'wt_s [Km/s]':>12s} {'h [m]':>7s} {'theta_s':>8s}  (t={td[-1]/3600:.1f} h)")
print(f"{'DALES 3.125m':14s} {ref['ustar']:9.3f} {ref['wt']:12.4f} {ref['zi']:7.1f} {ref['ts']:8.2f}  (zi: DALES def.)")

ft, at = plt.subplots(1, 3, figsize=(15, 4))
for a, k, yl in zip(at, ['ustar', 'wtheta', 'zi'], ['u* [m/s]', "w't' surface [K m/s]", 'h [m]']):
    a.plot(td/3600, f.variables[k][:], 'ko-', label='DALES 3.125 m'); a.set_xlabel('t [h]'); a.set_ylabel(yl); a.grid(alpha=.3)
fig, ax = plt.subplots(1, 4, figsize=(15, 5), sharey=True)
ax[0].plot(D['u'], zt, 'k', lw=2, label='DALES 3.125 m')
ax[1].plot(D['v'], zt, 'k', lw=2); ax[2].plot(D['thl'], zt, 'k', lw=2)
ax[3].plot(np.sqrt(D['uwt']**2 + D['vwt']**2), zm, 'k', lw=2)

for r in runs:
    d, lab = (r.split(':') + [r])[:2]
    s = np.loadtxt(d + '/gabls-surface.dat')
    last = s[(s[:,0] > t0) & (s[:,0] <= t1)]
    if len(last) == 0: last = s[-60:]
    print(f"{lab:14s} {last[:,2].mean():9.3f} {last[:,3].mean():12.4f} {last[:,4].mean():7.1f} {last[:,1].mean():8.2f}  (t={s[-1,0]/3600:.2f} h)")
    for a, j in zip(at, [2, 3, 4]): a.plot(s[:,0]/3600, s[:,j], lw=1, label=lab)
    P = []
    for fn in sorted(glob.glob(d + '/gabls-ts*-prof.dat')):
        tm = float(open(fn).readline().split('=')[1])
        if t0 < tm <= t1 + 1: P.append(np.loadtxt(fn))
    if not P:  # not reached the last hour: take the latest profile
        fn = sorted(glob.glob(d + '/gabls-ts*-prof.dat'))[-1]; P = [np.loadtxt(fn)]
        lab += f" (t={float(open(fn).readline().split('=')[1])/3600:.1f} h)"
    P = np.mean(P, axis=0); z = P[:,0]
    ax[0].plot(P[:,1], z, label=lab); ax[1].plot(P[:,2], z); ax[2].plot(P[:,3], z)
    ax[3].plot(np.sqrt((P[:,5]+P[:,8])**2 + (P[:,6]+P[:,9])**2), z)

for a, xl in zip(ax, ['u [m/s]', 'v [m/s]', 'theta [K]', '|stress| [m2/s2]']):
    a.set_xlabel(xl); a.grid(alpha=.3)
ax[0].set_ylabel('z [m]'); ax[0].set_ylim(0, 300); ax[2].set_xlim(262, 268)
ax[0].legend(fontsize=8); fig.suptitle('GABLS1, average over 8-9 h')
fig.tight_layout(); fig.savefig(out, dpi=110)
at[0].legend(fontsize=8); ft.tight_layout(); ft.savefig(out.replace('.png', '_time.png'), dpi=110)

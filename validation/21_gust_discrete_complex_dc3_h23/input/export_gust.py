"""LoadsKernel gust run -> csv of station loads over time.  usage: export_gust.py JOB OUT.csv"""
import h5py, numpy as np, sys, csv
job, out = sys.argv[1:3]
f = h5py.File(f'out/monstations_{job}.hdf5', 'r')
names = [n for n in f if n[:2] in ('WR', 'WL')]
t = f[names[0]]['0']['t'][()].squeeze()
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['t_s'] + [f'{n}_{c}' for n in names for c in ('Fz', 'Mx', 'My')])
    cols = np.hstack([f[n]['0']['loads'][()][:, [2, 3, 4]] for n in names])
    for a, r in zip(t, cols): w.writerow([f'{a:.4f}'] + [f'{x:.6g}' for x in r])
mx = f['WR01']['0']['loads'][()][:, 3]; s = t > .5
print(job, 'Mx0 %.0f max %.0f @%.2f min %.0f @%.2f end %.0f' % (mx[0], mx.max(), t[mx.argmax()], mx[s].min(), t[s][mx[s].argmin()], mx[-1]))

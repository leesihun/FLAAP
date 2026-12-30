import h5py, numpy as np, csv
f = h5py.File('out/monstations_jcl_dc3_maneuvers.hdf5', 'r')
names = [n for n in f if n[:2] in ('WR', 'WL')]
g = f[names[0]]; print(list(g)); print([x.decode() if isinstance(x,bytes) else x for x in g['subcases'][()]], g['loads'].shape)
sub = ['level', 'pullup', 'pushdown', 'roll_right', 'roll_left']
with open('ref_maneuvers.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['row', 'subcase', 'station', 'Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz'])
    for i, s in enumerate(g['subcases'][()]):
        for n in names: w.writerow([i, s.decode() if isinstance(s,bytes) else s, n] + ['%.6g' % x for x in f[n]['loads'][i]])

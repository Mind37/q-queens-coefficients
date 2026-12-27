"""Fit residual_check.py's k = 8, 9 rows, D_k/n^(k-1) = s n + a0 + a1/n + a2/n^2 + a3/n^3: s is the error in c_{k,1} (0 if right)."""
import numpy as np
from multiprocessing import Pool
from residual_check import row
if __name__ == '__main__':
    with Pool(6) as p:
        rows = p.map(row, range(6, 16), chunksize=1)
    n = np.array([r[0] for r in rows], float)
    A = np.array([n ** e for e in (1, 0, -1, -2, -3)]).T
    for k in (8, 9):
        for name, j in (('halved', 1), ('not halved', 2)):
            y = np.array([float(r[j][k]) for r in rows]) / n ** (k - 1)
            print(f'k={k} {name:>10}: s = {np.linalg.lstsq(A, y, rcond=None)[0][0]:.4g}')

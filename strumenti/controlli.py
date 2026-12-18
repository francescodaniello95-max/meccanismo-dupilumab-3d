#!/usr/bin/env python3
"""Controllo indipendente dei numeri mostrati dalla pagina (nessun codice in comune con index.html).

Uso:  python3 controlli.py CARTELLA_PDB      Serve numpy e i file 6WGL 1IAR 3BPL 3BPN 3BPO (.pdb) da RCSB PDB.
"""
import sys
import numpy as np
from prepara_contesto import T, kabsch
d = sys.argv[1]


def atoms(i, chains):
    out = []
    for l in open('%s/%s.pdb' % (d, i)):
        if l[:6] == 'ENDMDL':
            break
        if l[:4] == 'ATOM' and l[21] in chains and l[16] in ' A' and l[76:78].strip() != 'H':
            out.append((l[21], int(l[22:26]), T.get(l[17:20], 'X'), l[12:16].strip(), l[76:78].strip(), [float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return out


X = lambda L: np.array([a[5] for a in L])
D = lambda A, B: np.sqrt(((A[:, None] - B[None]) ** 2).sum(-1))


def contacts(A, B, c=4.0):
    m = D(X(A), X(B)).min(1)
    return list(dict.fromkeys(a[2] + str(a[1]) for a, v in zip(A, m) if v <= c))


def fit(i, d1):
    m = {a[1]: a for a in atoms(i, 'B') if a[3] == 'CA'}; r = {a[1]: a for a in atoms('6WGL', 'C') if a[3] == 'CA'}
    k = [x for x in m if x in r and m[x][2] == r[x][2] and (x < 98 or not d1)]
    P, Q, u = X([m[x] for x in k]), X([r[x] for x in k]), np.ones(len(k), bool)
    for _ in range(6):
        R, t = kabsch(P[u], Q[u]); e = np.linalg.norm(P @ R.T + t - Q, axis=1); u = e < 2.5
    return R, t, u.sum(), len(k), np.sqrt((e[u] ** 2).mean())


RAD = dict(C=1.70, N=1.55, O=1.52, S=1.80)


def sasa(L, n=960):
    k = np.arange(n) + .5; ph = np.arccos(1 - 2 * k / n); th = np.pi * (1 + 5 ** .5) * k
    S = np.c_[np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)]
    x, r, tot = X(L), np.array([RAD[a[4]] for a in L]) + 1.4, 0
    dd = D(x, x); np.fill_diagonal(dd, 1e9)
    for i in range(len(L)):
        nb = dd[i] < r[i] + r
        tot += 4 * np.pi * r[i] ** 2 * (D(x[i] + r[i] * S, x[nb]) >= r[nb]).all(1).mean()
    return tot


fab, rec = atoms('6WGL', 'AB'), atoms('6WGL', 'C')
print('epitopo', contacts(rec, fab)); print('paratopo', contacts(fab, rec))
A, B = [a for a in rec if a[4] in 'NO'], [a for a in fab if a[4] in 'NO']; m = D(X(A), X(B))
print('contatti polari', [(A[i][2] + str(A[i][1]), B[j][0] + ':' + B[j][2] + str(B[j][1]), round(float(m[i, j]), 2)) for i, j in zip(*np.where(m <= 3.5))])
for i, cyt in (('1IAR', 'IL-4'), ('3BPL', 'IL-4'), ('3BPN', 'IL-4'), ('3BPO', 'IL-13')):
    print(i, cyt, len(contacts(atoms(i, 'B'), atoms(i, 'A'))), contacts(atoms(i, 'B'), atoms(i, 'A')))
    for d1 in (False, True):
        R, t, n, tot, r = fit(i, d1)
        print('   %-8s %d/%d CA, RMSD %.2f A;' % ('solo D1' if d1 else 'tutta', n, tot, r), {c: '%.1f%%' % (100 * (D(X(atoms(i, c)) @ R.T + t, X(fab)).min(1) < 3).mean()) for c in 'AC' if atoms(i, c)})
q = [a for a in atoms('1IAR', 'A') if a[1] == 88 and a[3][0] == 'N' and a[3] != 'N']; z = [a for a in atoms('1IAR', 'B') if a[1] == 72 and a[3] in ('OD1', 'OD2')]
print('1IAR IL-4 R88 - D72: %.2f A' % D(X(q), X(z)).min())
q = [a for a in fab if a[0] == 'A' and a[1] == 106 and a[3] in ('NE', 'NH1', 'NH2')]; z = [a for a in rec if a[1] == 72 and a[3] in ('OD1', 'OD2')]
print('6WGL dupilumab R106(H) - D72: %.2f A' % D(X(q), X(z)).min())
print('area sepolta per lato: %.0f A2' % ((sasa(rec) + sasa(fab) - sasa(rec + fab)) / 2))

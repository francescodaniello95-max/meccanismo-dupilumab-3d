#!/usr/bin/env python3
"""Prepara contesto.json: le strutture di contesto del modello 3D (solo atomi C-alfa).

Uso:  python3 prepara_contesto.py CARTELLA_PDB USCITA.json
Serve solo numpy. Nella cartella devono esserci i file, scaricati da RCSB PDB e AlphaFold DB:
  6WGL.pdb 3BPL.pdb 3BPO.pdb 5DK3.pdb 7T6F.pdb 4Y5W.pdb
  AF_P23458.pdb (JAK1) AF_P52333.pdb (JAK3) AF_P29597.pdb (TYK2)

Cosa fa
  IgG4  Fc e secondo braccio: dupilumab non ha una struttura intera. La geometria e' quella di
        pembrolizumab (5DK3, IgG4 intera, 2,28 A), sovrapposta ai domini costanti CH1+CL del Fab 6WGL.
  JAK   Dimero attivo di JAK1 (7T6F, crio-EM 3,6 A, topo). Le sequenze umane di JAK1, JAK3 e TYK2
        vengono da AlphaFold e sono sovrapposte dominio per dominio (FERM-SH2, pseudochinasi, chinasi).
        E' quindi un modello per omologia, non una struttura sperimentale di questi recettori.
  STAT6 Dimero fosforilato legato al DNA (4Y5W, 3,1 A), catene B e D, DNA E ed F.
"""
import json, os, sys
import numpy as np

T = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K',
         MET='M', PHE='F', PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V', PTR='Y', SEP='S', TPO='T')
AA = "ARNDCQEGHILKMFPSTWYV"
BLOSUM62 = """4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
B62 = {(x, y): int(v) for x, r in zip(AA, BLOSUM62.split('\n')) for y, v in zip(AA, r.split())}
log = []


def ca(folder, name, chain, atom='CA'):
    """{numero: (lettera, xyz, B)} degli atomi richiesti, solo primo modello e conformazione A."""
    m = {}
    for l in open(os.path.join(folder, name + '.pdb')):
        if l[:6] == 'ENDMDL':
            break
        if l[:6] in ('ATOM  ', 'HETATM') and l[21] == chain and l[12:16].strip() == atom and l[16] in ' A' and l[26] == ' ':
            if atom != 'CA' or l[17:20].strip() in T:
                m[int(l[22:26])] = (T.get(l[17:20].strip(), '-'), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]), float(l[60:66]))
    return m


def kabsch(P, Q):
    p, q = P.mean(0), Q.mean(0)
    U, _, V = np.linalg.svd((P - p).T @ (Q - q))
    R = V.T @ np.diag([1, 1, np.sign(np.linalg.det(V.T @ U.T))]) @ U.T
    return R, q - R @ p


def robust(P, Q, cut=3.0):
    """Sovrapposizione che esclude in modo iterativo le coppie oltre 3 A."""
    use = np.ones(len(P), bool)
    for _ in range(12):
        R, t = kabsch(P[use], Q[use])
        e = np.linalg.norm(P @ R.T + t - Q, axis=1)
        new = e < max(cut, np.percentile(e, 40))
        if (new == use).all():
            break
        use = new
    return R, t, int(use.sum()), float(np.sqrt((e[use] ** 2).mean()))


def align(m1, m2, gap=-8.0, ext=-1.0):
    """Allineamento globale di sequenza (Needleman-Wunsch, gap affini, BLOSUM62)."""
    k1, k2 = sorted(m1), sorted(m2)
    a, b = [m1[k][0] for k in k1], [m2[k][0] for k in k2]
    n, m, NI = len(a), len(b), -1e9
    H = np.full((n + 1, m + 1), NI); E = H.copy(); F = H.copy(); Tr = np.zeros((n + 1, m + 1, 3), int); H[0, 0] = 0
    F[1:, 0] = gap + ext * np.arange(n); E[0, 1:] = gap + ext * np.arange(m)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            c = (H[i-1, j-1], E[i-1, j-1], F[i-1, j-1]); k = int(np.argmax(c)); H[i, j] = c[k] + B62[a[i-1], b[j-1]]; Tr[i, j, 0] = k
            c = (H[i, j-1] + gap, E[i, j-1] + ext, F[i, j-1] + gap); k = int(np.argmax(c)); E[i, j] = c[k]; Tr[i, j, 1] = k
            c = (H[i-1, j] + gap, E[i-1, j] + gap, F[i-1, j] + ext); k = int(np.argmax(c)); F[i, j] = c[k]; Tr[i, j, 2] = k
    i, j, s, out = n, m, int(np.argmax([H[n, m], E[n, m], F[n, m]])), []
    while i > 0 and j > 0:
        k = Tr[i, j, s]
        if s == 0:
            out.append((k1[i-1], k2[j-1])); i -= 1; j -= 1
        elif s == 1:
            j -= 1
        else:
            i -= 1
        s = k
    return out[::-1]


def xyz(m, keys=None):
    return np.array([m[k][1] for k in (keys or sorted(m))])


def unit(v):
    return v / np.linalg.norm(v)


def pack(P):
    """Coordinate in decimi di A, come differenze successive: compatto e senza perdita oltre 0,05 A."""
    q = np.round(np.asarray(P) * 10).astype(int)
    return np.vstack([q[:1], np.diff(q, axis=0)]).ravel().tolist()


def antibody(d):
    H, L = ca(d, '6WGL', 'A'), ca(d, '6WGL', 'B')
    rec = xyz(ca(d, '6WGL', 'C'))
    best = None
    for h1, l1, h2, l2 in (('B', 'A', 'G', 'F'), ('G', 'F', 'B', 'A')):
        h, l = ca(d, '5DK3', h1), ca(d, '5DK3', l1)
        hh, ll = [(a, b) for a, b in align(h, H) if b > 125], [(a, b) for a, b in align(l, L) if b > 114]
        R, t, n, r = robust(np.array([h[a][1] for a, _ in hh] + [l[a][1] for a, _ in ll]), np.array([H[b][1] for _, b in hh] + [L[b][1] for _, b in ll]))
        fc = {c: {k: v[1] @ R.T + t for k, v in ca(d, '5DK3', c).items() if k >= 216} for c in (h1, h2)}
        # secondo braccio: il Fab di dupilumab portato sull'altro braccio
        o, p = ca(d, '5DK3', h2), ca(d, '5DK3', l2)
        hh, ll = [(a, b) for a, b in align(o, H) if b > 125], [(a, b) for a, b in align(p, L) if b > 114]
        R2, t2, n2, r2 = robust(np.array([H[b][1] for _, b in hh] + [L[b][1] for _, b in ll]), np.array([o[a][1] for a, _ in hh] + [p[a][1] for a, _ in ll]) @ R.T + t)
        allp = np.vstack([np.array(list(fc[c].values())) for c in fc])
        d0 = float(np.linalg.norm(allp.mean(0) - rec.mean(0)))
        if best is None or d0 > best[0]:
            best = (d0, fc, R2, t2, (h1 + l1, n, r, n2, r2))
    _, fc, R2, t2, info = best
    log.append('IgG4 5DK3 %s: CH1+CL %d CA, RMSD %.2f A; secondo braccio %d CA, RMSD %.2f A' % info)
    return {'fc': [pack([c[k] for k in sorted(c)]) for c in fc.values()], 'fab2': {'R': np.round(R2, 6).tolist(), 't': np.round(t2, 3).tolist()}}


def kinases(d):
    J = {c: ca(d, '7T6F', c) for c in 'ABCD'}
    # assi: y = asse binario del dimero (verso la membrana), x = dal peptide C al peptide D
    k = sorted(set(J['A']) & set(J['B']))
    R, t = kabsch(xyz(J['A'], k), xyz(J['B'], k))
    w, v = np.linalg.eig(R); y = unit(np.real(v[:, np.argmin(abs(w - 1))]))
    n1, n2 = J['C'][min(J['C'])][1], J['D'][min(J['D'])][1]
    o = (n1 + n2) / 2
    if (o - (xyz(J['A']).mean(0) + xyz(J['B']).mean(0)) / 2) @ y < 0:
        y = -y
    x = n2 - n1; x = unit(x - (x @ y) * y); M = np.array([x, y, np.cross(x, y)])
    to = lambda P: (np.asarray(P) - o) @ M.T
    out = {'pepA': pack(to(xyz(J['C']))), 'pepB': pack(to(xyz(J['D'])))}
    dom = (('FERM-SH2', 34, 545), ('PK', 583, 855), ('TK', 875, 1153))
    for name, acc, ch in (('jak1', 'P23458', 'A'), ('jak3', 'P52333', 'B'), ('tyk2', 'P29597', 'B')):
        h = ca(d, 'AF_' + acc, 'A'); pr = align(h, J['A']); P, seg = [], []
        for nm, lo, hi in dom:
            q = [(a, b) for a, b in pr if lo <= b <= hi and b in J[ch] and h[a][2] > 60]
            R, t, n, r = robust(xyz(h, [a for a, _ in q]), xyz(J[ch], [b for _, b in q]))
            keys = [i for i in range(q[0][0], q[-1][0] + 1) if h[i][2] > 60]
            P += [h[i][1] @ R.T + t for i in keys]; seg.append(len(keys))
            log.append('%s %s: %d di %d CA entro 3 A, RMSD %.2f A' % (name, nm, n, len(q), r))
        idn = np.mean([h[a][0] == J['A'][b][0] for a, b in pr])
        log.append('%s: identita di sequenza con 7T6F %.0f%%' % (name, 100 * idn))
        out[name] = {'ca': pack(to(P)), 'seg': seg}
    return out


def stat6(d):
    B, D = ca(d, '4Y5W', 'B'), ca(d, '4Y5W', 'D')
    k = sorted(set(B) & set(D)); R, t = kabsch(xyz(B, k), xyz(D, k))
    dna = [xyz(ca(d, '4Y5W', c, atom="C1'")) for c in 'EF']
    allp = np.vstack([xyz(B), xyz(D)]); c = allp.mean(0); dn = np.vstack(dna)
    w, v = np.linalg.eig(R); y = unit(np.real(v[:, np.argmin(abs(w - 1))]))
    if (c - dn.mean(0)) @ y < 0:
        y = -y
    x = xyz(D).mean(0) - xyz(B).mean(0); x = unit(x - (x @ y) * y); M = np.array([x, y, np.cross(x, y)])
    to = lambda P: (np.asarray(P) - c) @ M.T
    log.append('STAT6 4Y5W: catene B (%d CA) e D (%d CA), RMSD tra le due %.2f A' % (len(B), len(D), np.sqrt(((xyz(B, k) @ R.T + t - xyz(D, k)) ** 2).sum(1).mean())))
    idx = lambda m, r: [i for i, n in enumerate(sorted(m)) if n == r][0]  # R562: tasca SH2; Y641: tirosina fosforilata
    return {'a': pack(to(xyz(B))), 'b': pack(to(xyz(D))), 'pocket': [idx(B, 562), idx(D, 562)], 'py': [idx(B, 641), idx(D, 641)], 'dna': [pack(to(s)) for s in dna]}


if __name__ == '__main__':
    d, out = sys.argv[1:3]
    ctx = {'ig': antibody(d), 'jak': kinases(d), 'stat': stat6(d)}
    json.dump(ctx, open(out, 'w'), separators=(',', ':'))
    print('\n'.join(log)); print(out, os.path.getsize(out), 'byte')

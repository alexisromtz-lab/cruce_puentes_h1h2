#!/usr/bin/env python3
"""Fallback exacto de solo rango para el metodo (c) (v1.2.0).

- `rango_bareiss`: rango entero exacto por eliminacion fraccion-libre de
  Bareiss con pivoteo completo; en v1.2.0 elige el pivote de menor valor
  absoluto en la columna activa (con barrido de respaldo en la submatriz)
  y evita divisiones y comprobaciones redundantes cuando prev == 1.
- `rango_phi_exacto`: rango exacto en Z[phi] combinando extraccion de
  pivotes unidad con reduccion dispersa indexada por columna base (heap),
  promocion iterativa por 2 o por pi = phi - 3 cuando todo el residual es
  divisible, realificacion del residual y rango entero de Bareiss.

Solo int y aritmetica exacta en Z[phi]; cero float, cero reloj, cero
red, cero aleatoriedad.
"""

import heapq


def rango_bareiss(M):
    """Rango exacto de una matriz entera por Bareiss con pivoteo completo."""
    A = [list(row) for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    prev = 1
    while r < m and r < n:
        bi = None
        bv = 0
        for i in range(r, m):
            v = A[i][r]
            if v:
                av = v if v > 0 else -v
                if bi is None or av < bv:
                    bi = i
                    bv = av
        j = r
        if bi is None:
            for i in range(r, m):
                Ai = A[i]
                for jj in range(r + 1, n):
                    if Ai[jj]:
                        bi = i
                        j = jj
                        break
                if bi is not None:
                    break
            if bi is None:
                break
        if bi != r:
            A[r], A[bi] = A[bi], A[r]
        if j != r:
            for ii in range(r, m):
                row = A[ii]
                row[r], row[j] = row[j], row[r]
        Ar = A[r]
        p = Ar[r]
        if prev == 1:
            for i in range(r + 1, m):
                Ai = A[i]
                f = Ai[r]
                if f:
                    for jj in range(r + 1, n):
                        Ai[jj] = Ai[jj] * p - f * Ar[jj]
                else:
                    for jj in range(r + 1, n):
                        Ai[jj] = Ai[jj] * p
                Ai[r] = 0
        else:
            for i in range(r + 1, m):
                Ai = A[i]
                f = Ai[r]
                if f:
                    for jj in range(r + 1, n):
                        Ai[jj] = (Ai[jj] * p - f * Ar[jj]) // prev
                else:
                    for jj in range(r + 1, n):
                        Ai[jj] = (Ai[jj] * p) // prev
                Ai[r] = 0
        for jj in range(r + 1, n):
            Ar[jj] = 0
        prev = p
        r += 1
    return r


def rango_phi_exacto(filas, m=None, n=None):
    """Rango exacto en Z[phi] de filas dispersas dict col -> (a, b)."""
    rows = []
    for r in filas:
        rr = {}
        for c, v in r.items():
            if v[0] or v[1]:
                rr[c] = v
        if rr:
            rows.append(rr)
    b_cols = []
    b_items = []
    b_idx = {}
    residual = rows
    zero = (0, 0)
    one = (1, 0)
    while True:
        while True:
            new_res = []
            added = False
            for row in residual:
                heap = []
                for c in row:
                    idx = b_idx.get(c)
                    if idx is not None:
                        heap.append(idx)
                if heap:
                    heapq.heapify(heap)
                    while heap:
                        idx = heapq.heappop(heap)
                        cc = b_cols[idx]
                        f = row.get(cc)
                        if not f:
                            continue
                        fa, fb = f
                        for c2, (ba, bb) in b_items[idx]:
                            ra, rb = row.get(c2, zero)
                            na = ra - (fa * ba + fb * bb)
                            nb = rb - (fa * bb + fb * ba + fb * bb)
                            if na or nb:
                                row[c2] = (na, nb)
                                j = b_idx.get(c2)
                                if j is not None:
                                    heapq.heappush(heap, j)
                            else:
                                row.pop(c2, None)
                if not row:
                    continue
                cu = None
                cval = None
                cnorm = None
                for c, (a, b) in row.items():
                    nrm = a * a + a * b - b * b
                    if nrm == 1 or nrm == -1:
                        if cu is None or c < cu:
                            cu = c
                            cval = (a, b)
                            cnorm = nrm
                if cu is not None:
                    a, b = cval
                    ia = cnorm * (a + b)
                    ib = -cnorm * b
                    nr = {}
                    for c2, (aa, bb) in row.items():
                        na = ia * aa + ib * bb
                        nb = ia * bb + ib * aa + ib * bb
                        if na or nb:
                            nr[c2] = (na, nb)
                    assert nr.get(cu) == one
                    idx = len(b_cols)
                    b_cols.append(cu)
                    b_items.append(tuple(nr.items()))
                    b_idx[cu] = idx
                    added = True
                else:
                    new_res.append(row)
            residual = new_res
            if not added:
                break
        if not residual:
            return len(b_cols)
        all2 = True
        allpi = True
        for row in residual:
            for a, b in row.values():
                if all2 and ((a & 1) or (b & 1)):
                    all2 = False
                if allpi and ((-2 * a - b) % 5 != 0
                              or (-a - 3 * b) % 5 != 0):
                    allpi = False
                if not all2 and not allpi:
                    break
            if not all2 and not allpi:
                break
        if all2:
            for row in residual:
                for cc in list(row.keys()):
                    a, b = row[cc]
                    row[cc] = (a // 2, b // 2)
            continue
        if allpi:
            for row in residual:
                for cc in list(row.keys()):
                    a, b = row[cc]
                    row[cc] = ((-2 * a - b) // 5, (-a - 3 * b) // 5)
            continue
        break
    cols = set()
    for row in residual:
        cols.update(row.keys())
    cols = sorted(cols)
    nc = len(cols)
    R2 = []
    for row in residual:
        fila0 = [0] * (2 * nc)
        fila1 = [0] * (2 * nc)
        for k, cc in enumerate(cols):
            a, b = row.get(cc, zero)
            if a or b:
                fila0[2 * k] = a
                fila0[2 * k + 1] = b
                fila1[2 * k] = b
                fila1[2 * k + 1] = a + b
        R2.append(fila0)
        R2.append(fila1)
    r = rango_bareiss(R2)
    assert r % 2 == 0, r
    return len(b_cols) + r // 2

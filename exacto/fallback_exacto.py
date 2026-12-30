#!/usr/bin/env python3
"""Fallback exacto de solo rango para el metodo (c) (v1.1.0).

- `rango_bareiss`: rango entero exacto por eliminacion fraccion-libre de
  Bareiss con pivoteo completo (fila y columna).
- `rango_phi_exacto`: rango exacto en Z[phi] combinando extraccion de
  pivotes unidad con reduccion dispersa, promocion iterativa por 2 o por
  pi = phi - 3 cuando todo el residual es divisible, realificacion del
  residual y rango entero de Bareiss.

Solo int y aritmetica exacta en Z[phi]; cero float, cero reloj, cero
red, cero aleatoriedad.
"""

from exacto.perfil_truncacion_4d_snf_global import (
    ZERO,
    ONE,
    div2,
    div_pi,
    is_unit,
    mul,
    sub,
    unit_inv,
)


def rango_bareiss(M):
    """Rango exacto de una matriz entera por Bareiss con pivoteo completo."""
    A = [list(row) for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    prev = 1
    while r < m and r < n:
        piv = None
        for i in range(r, m):
            Ai = A[i]
            for j in range(r, n):
                if Ai[j]:
                    piv = (i, j)
                    break
            if piv is not None:
                break
        if piv is None:
            break
        i, j = piv
        if i != r:
            A[r], A[i] = A[i], A[r]
        if j != r:
            for row in A:
                row[r], row[j] = row[j], row[r]
        p = A[r][r]
        Ar = A[r]
        for i in range(r + 1, m):
            Ai = A[i]
            f = Ai[r]
            if f:
                for j in range(r + 1, n):
                    num = Ai[j] * p - f * Ar[j]
                    assert num % prev == 0, (r, i, j, num, prev)
                    Ai[j] = num // prev
            else:
                for j in range(r + 1, n):
                    num = Ai[j] * p
                    assert num % prev == 0, (r, i, j, num, prev)
                    Ai[j] = num // prev
            Ai[r] = 0
        for j in range(r + 1, n):
            Ar[j] = 0
        prev = p
        r += 1
    return r


def _div2_ok(v):
    return v[0] % 2 == 0 and v[1] % 2 == 0


def _divpi_ok(v):
    a, b = v
    return (-2 * a - b) % 5 == 0 and (-a - 3 * b) % 5 == 0


def _reduce_row(row, basis_cols, basis_rows):
    for idx, cc in enumerate(basis_cols):
        f = row.get(cc)
        if f is not None:
            br = basis_rows[idx]
            for c2, bv in br.items():
                nv = sub(row.get(c2, ZERO), mul(f, bv))
                if nv == ZERO:
                    row.pop(c2, None)
                else:
                    row[c2] = nv
    return row


def _find_unit(row):
    best = None
    for c, v in row.items():
        if is_unit(v) and (best is None or c < best):
            best = c
    return best


def rango_phi_exacto(filas, m=None, n=None):
    """Rango exacto en Z[phi] de filas dispersas dict col -> (a, b)."""
    rows = []
    for r in filas:
        rr = {c: v for c, v in r.items() if v != ZERO}
        if rr:
            rows.append(rr)
    basis_cols = []
    basis_rows = []
    residual = rows
    while True:
        while True:
            new_res = []
            added = False
            for row in residual:
                _reduce_row(row, basis_cols, basis_rows)
                if not row:
                    continue
                cu = _find_unit(row)
                if cu is not None:
                    inv = unit_inv(row[cu])
                    nr = {}
                    for cc, v in row.items():
                        nv = mul(inv, v)
                        if nv != ZERO:
                            nr[cc] = nv
                    assert nr.get(cu) == ONE
                    basis_cols.append(cu)
                    basis_rows.append(nr)
                    added = True
                else:
                    new_res.append(row)
            residual = new_res
            if not added:
                break
        if not residual:
            return len(basis_cols)
        if all(_div2_ok(v) for row in residual for v in row.values()):
            for row in residual:
                for cc in list(row.keys()):
                    row[cc] = div2(row[cc])
            continue
        if all(_divpi_ok(v) for row in residual for v in row.values()):
            for row in residual:
                for cc in list(row.keys()):
                    row[cc] = div_pi(row[cc])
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
            a, b = row.get(cc, ZERO)
            if a or b:
                fila0[2 * k] = a
                fila0[2 * k + 1] = b
                fila1[2 * k] = b
                fila1[2 * k + 1] = a + b
        R2.append(fila0)
        R2.append(fila1)
    r = rango_bareiss(R2)
    assert r % 2 == 0, r
    return len(basis_cols) + r // 2

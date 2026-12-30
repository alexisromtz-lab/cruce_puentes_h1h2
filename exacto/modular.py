#!/usr/bin/env python3
"""Filtro modular exacto para el metodo (c) del benchmark H1+H2.

Solo enteros: rango sobre F_p (matrices enteras densas), rango sobre
F_p[phi]/(phi^2 - phi - 1) (filas dispersas en Z[phi]) para p=11 (partido,
dos raices) y p=2,3 (cuerpo F_{p^2}). Cero floats, cero red, cero reloj.
"""


def rango_mod_p(M, p):
    """Rango sobre F_p por eliminacion gaussiana directa (solo avance)."""
    A = [[x % p for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        fila = [(x * inv) % p for x in A[r]]
        A[r] = fila
        for i in range(r + 1, m):
            f = A[i][c]
            if f:
                Ai = A[i]
                Ai[c] = 0
                for j in range(c + 1, n):
                    Ai[j] = (Ai[j] - f * fila[j]) % p
        r += 1
        if r == m:
            break
    return r


def rango_phi_raiz(filas, p, raiz):
    """Rango sobre F_p de filas dispersas en Z[phi] via phi -> raiz mod p."""
    base = {}
    rank = 0
    for re in filas:
        row = {}
        for c, (a, b) in re.items():
            v = (a + b * raiz) % p
            if v:
                row[c] = v
        while row:
            c = min(row)
            b = base.get(c)
            if b is None:
                inv = pow(row[c], p - 2, p)
                row = {cc: (vv * inv) % p for cc, vv in row.items()}
                base[c] = row
                rank += 1
                break
            f = row[c]
            for cc, bv in b.items():
                nv = (row.get(cc, 0) - f * bv) % p
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


_TABLAS_FP2 = {}


def _tablas_fp2(p):
    if p in _TABLAS_FP2:
        return _TABLAS_FP2[p]
    q = p * p
    # Codificacion a + p*b para a + b*phi en F_p[phi]/(phi^2-phi-1).
    mul = [[0] * q for _ in range(q)]
    sub = [[0] * q for _ in range(q)]
    for x in range(q):
        a = x % p
        b = x // p
        for y in range(q):
            c = y % p
            d = y // p
            e0 = (a * c + b * d) % p
            e1 = (a * d + b * c + b * d) % p
            mul[x][y] = e0 + p * e1
            sub[x][y] = (a - c) % p + p * ((b - d) % p)
    inv = [0] * q
    for x in range(1, q):
        for y in range(1, q):
            if mul[x][y] == 1:
                inv[x] = y
                break
        assert inv[x] != 0, (p, x)
    _TABLAS_FP2[p] = (mul, sub, inv)
    return _TABLAS_FP2[p]


def rango_phi_fp2(filas, p):
    """Rango sobre F_{p^2} = F_p[phi]/(phi^2 - phi - 1), p in {2,3}."""
    mul, sub, inv = _tablas_fp2(p)
    base = {}
    rank = 0
    for re in filas:
        row = {}
        for c, (a, b) in re.items():
            v = (a % p) + p * (b % p)
            if v:
                row[c] = v
        while row:
            c = min(row)
            b = base.get(c)
            if b is None:
                iv = inv[row[c]]
                nr = {}
                for cc, vv in row.items():
                    nv = mul[vv][iv]
                    if nv:
                        nr[cc] = nv
                base[c] = nr
                rank += 1
                break
            f = row[c]
            mf = mul[f]
            for cc, bv in b.items():
                nv = sub[row.get(cc, 0)][mf[bv]]
                if nv:
                    row[cc] = nv
                elif cc in row:
                    del row[cc]
    return rank


def rango_phi_modular(filas, p):
    """Rango modular en F_{p^2} si p inerte, o maximo sobre raices si parte."""
    if p == 11:
        r1 = rango_phi_raiz(filas, p, 4)
        r2 = rango_phi_raiz(filas, p, 8)
        return r1 if r1 >= r2 else r2
    assert p in (2, 3), p
    return rango_phi_fp2(filas, p)

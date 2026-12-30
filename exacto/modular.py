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


# ---------------------------------------------------------------------------
# Refinamiento p-adico k=2 (v1.1.0)
# ---------------------------------------------------------------------------
def rho_mod_p2(M, p):
    """Rango sobre Z/p^2: numero de factores invariantes con v_p < 2.

    Pivotes unidad modulo p en la submatriz activa (eliminacion de fila);
    el residual restante es divisible por p, se divide por p y se calcula
    su rango sobre F_p.  Coincide con rho_mod_pk(M, p, 2).
    """
    assert p in (2, 3, 11), p
    mod = p * p
    A = [[x % mod for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    while r < m and r < n:
        piv = None
        for i in range(r, m):
            Ai = A[i]
            for j in range(r, n):
                if Ai[j] % p:
                    piv = (i, j)
                    break
            if piv is not None:
                break
        if piv is None:
            break
        i0, j0 = piv
        if i0 != r:
            A[r], A[i0] = A[i0], A[r]
        if j0 != r:
            for row in A:
                row[r], row[j0] = row[j0], row[r]
        pv = A[r][r] % mod
        inv = pow(pv, -1, mod)
        Ar = A[r]
        for i in range(r + 1, m):
            Ai = A[i]
            f = (Ai[r] * inv) % mod
            if f:
                Ai[r] = 0
                for j in range(r + 1, n):
                    Ai[j] = (Ai[j] - f * Ar[j]) % mod
            else:
                Ai[r] = 0
        r += 1
    # La submatriz activa (filas r..m, columnas r..n) no tiene unidades:
    # todas sus entradas son divisibles por p.
    residual = [[(A[i][j] // p) % p for j in range(r, n)]
                for i in range(r, m)]
    rank = r
    if residual and residual[0]:
        rank += rango_mod_p(residual, p)
    return rank


RAICES_P2_11 = (37, 85)


def _rango_fp_sparse(filas, p):
    """Rango sobre F_p de filas dispersas dict col -> int."""
    base = {}
    rank = 0
    for re in filas:
        row = {}
        for c, v in re.items():
            vv = v % p
            if vv:
                row[c] = vv
        while row:
            c = min(row)
            b = base.get(c)
            if b is None:
                inv = pow(row[c], p - 2, p)
                nr = {}
                for cc, vv in row.items():
                    nv = (vv * inv) % p
                    if nv:
                        nr[cc] = nv
                base[c] = nr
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


def rho_phi_p2_raiz(filas, p, raiz):
    """rho_2 en Z[phi] para p partido, evaluando phi -> raiz mod p^2.

    `raiz` debe satisfacer raiz^2 - raiz - 1 = 0 mod p^2 (para p=11,
    raices levantadas 37 y 85 modulo 121).  Calcula el rango sobre Z/p^2
    de la matriz evaluada mediante pivotes unidad y rango mod p del
    residual dividido por p.
    """
    mod = p * p
    assert (raiz * raiz - raiz - 1) % mod == 0, (p, raiz)
    residual = []
    for r0 in filas:
        rr = {}
        for c, (a, b) in r0.items():
            v = (a + b * raiz) % mod
            if v:
                rr[c] = v
        if rr:
            residual.append(rr)
    basis_cols = []
    basis_rows = []
    while True:
        new = []
        added = False
        for row in residual:
            for idx, cc in enumerate(basis_cols):
                f = row.get(cc)
                if f:
                    br = basis_rows[idx]
                    for c2, bv in br.items():
                        nv = (row.get(c2, 0) - f * bv) % mod
                        if nv:
                            row[c2] = nv
                        elif c2 in row:
                            del row[c2]
            if not row:
                continue
            piv = None
            for cc, v in row.items():
                if v % p:
                    if piv is None or cc < piv[0]:
                        piv = (cc, v)
            if piv is not None:
                cc, pv = piv
                inv = pow(pv, -1, mod)
                nr = {}
                for c2, v in row.items():
                    nv = (v * inv) % mod
                    if nv:
                        nr[c2] = nv
                assert nr.get(cc) == 1
                basis_cols.append(cc)
                basis_rows.append(nr)
                added = True
            else:
                new.append(row)
        residual = new
        if not added:
            break
    r = len(basis_cols)
    if residual:
        div = []
        for row in residual:
            assert all(v % p == 0 for v in row.values())
            div.append({c: (v // p) % p for c, v in row.items()})
        r += _rango_fp_sparse(div, p)
    return r


_TABLAS_P2_PHI = {}


def _tablas_p2_phi(p):
    if p in _TABLAS_P2_PHI:
        return _TABLAS_P2_PHI[p]
    mod = p * p
    q = mod * mod

    def enc(a, b):
        return (a % mod) + mod * (b % mod)

    def dec(x):
        return x % mod, x // mod

    mul = [[0] * q for _ in range(q)]
    sub = [[0] * q for _ in range(q)]
    for x in range(q):
        a, b = dec(x)
        for y in range(q):
            c, d = dec(y)
            e0 = (a * c + b * d) % mod
            e1 = (a * d + b * c + b * d) % mod
            mul[x][y] = enc(e0, e1)
            sub[x][y] = enc(a - c, b - d)
    inv = [0] * q
    isunit = [False] * q
    one = enc(1, 0)
    for x in range(q):
        a, b = dec(x)
        if not (a % p == 0 and b % p == 0):
            isunit[x] = True
            n = (a * a + a * b - b * b) % mod
            ni = pow(n, -1, mod)
            inv[x] = enc((a + b) * ni, (-b) * ni)
            assert mul[x][inv[x]] == one, (p, x, a, b, n, ni)
    _TABLAS_P2_PHI[p] = (mod, mul, sub, inv, isunit, dec, enc)
    return _TABLAS_P2_PHI[p]


def rho_phi_p2_inert(filas, p):
    """rho_2 en Z[phi] para p inerte (p=2,3) sobre O/(p^2).

    O/(p^2) se codifica como pares (a mod p^2, b mod p^2); se extraen
    pivotes unidad, el residual divisible por p se divide por p y se
    calcula su rango sobre O/(p) = F_{p^2}.
    """
    assert p in (2, 3), p
    mod, mul, sub, inv, isunit, dec, enc = _tablas_p2_phi(p)
    residual = []
    for r0 in filas:
        rr = {}
        for c, (a, b) in r0.items():
            x = enc(a, b)
            if x:
                rr[c] = x
        if rr:
            residual.append(rr)
    basis_cols = []
    basis_rows = []
    while True:
        new = []
        added = False
        for row in residual:
            for idx, cc in enumerate(basis_cols):
                f = row.get(cc)
                if f:
                    br = basis_rows[idx]
                    mf = mul[f]
                    for c2, bv in br.items():
                        nv = sub[row.get(c2, 0)][mf[bv]]
                        if nv:
                            row[c2] = nv
                        elif c2 in row:
                            del row[c2]
            if not row:
                continue
            piv = None
            for cc, v in row.items():
                if isunit[v]:
                    if piv is None or cc < piv[0]:
                        piv = (cc, v)
            if piv is not None:
                cc, pv = piv
                iv = inv[pv]
                nr = {}
                for c2, v in row.items():
                    nv = mul[v][iv]
                    if nv:
                        nr[c2] = nv
                assert nr.get(cc) == 1, (p, cc)
                basis_cols.append(cc)
                basis_rows.append(nr)
                added = True
            else:
                new.append(row)
        residual = new
        if not added:
            break
    r = len(basis_cols)
    if residual:
        filas2 = []
        for row in residual:
            rr = {}
            for c, v in row.items():
                a, b = dec(v)
                assert a % p == 0 and b % p == 0, (p, c, a, b)
                rr[c] = ((a // p) % p, (b // p) % p)
            filas2.append(rr)
        r += rango_phi_fp2(filas2, p)
    return r


def rho_phi_p2(filas, p):
    """rho_2 en Z[phi]: maximo sobre raices levantadas (p=11) o inerte."""
    if p == 11:
        r1 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[0])
        r2 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[1])
        return r1 if r1 >= r2 else r2
    assert p in (2, 3), p
    return rho_phi_p2_inert(filas, p)

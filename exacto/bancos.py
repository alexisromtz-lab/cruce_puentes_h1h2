#!/usr/bin/env python3
"""Bancos exactos fijos del benchmark H1+H2.

Solo int / fractions.Fraction; cero floats, cero reloj, cero red.
Construye los 29 casos definidos en PREREGISTRO_H1_H2.md.
"""

from fractions import Fraction

from exacto.perfil_laplacianos_politopos import (
    construir_5_celda,
    construir_16_celda,
    construir_8_celda,
    construir_24_celda,
    construir_esqueleto_600,
    lap_hodge,
    reducir_cofactor,
)
from exacto.perfil_truncacion_4d import (
    vertices_5,
    vertices_16,
    vertices_8,
    vertices_24,
    aristas_racionales,
    matriz_rigidez,
    truncar_aureo,
)
from exacto.perfil_truncacion_4d_p1f5 import construir_par
from exacto.perfil_truncacion_4d_smith_phi import filas_rigidez_primitivas
from exacto import perfil_rigidez_politopos as rig_pol


# ---------------------------------------------------------------------------
# Laplacianos de Hodge de 4-politopos (17 casos)
# ---------------------------------------------------------------------------
def _laplacianos_politopos():
    casos = []
    complejos = [
        ("5-celda", construir_5_celda()),
        ("16-celda", construir_16_celda()),
        ("8-celda", construir_8_celda(construir_16_celda())),
        ("24-celda", construir_24_celda()),
    ]
    for nombre, (ds, dims) in complejos:
        assert len(ds) == 3
        assert len(dims) == 4
        # d_{k-1} d_k = 0 para los bordes
        for k in range(1, len(ds)):
            A, B = ds[k - 1], ds[k]
            assert len(A) == dims[k - 1] and len(A[0]) == dims[k]
            assert len(B) == dims[k] and len(B[0]) == dims[k + 1]
            for i in range(len(A)):
                for j in range(len(B[0])):
                    s = 0
                    for t in range(len(B)):
                        s += A[i][t] * B[t][j]
                    assert s == 0
        for k in range(4):
            dlo = ds[k - 1] if k >= 1 else None
            dhi = ds[k] if k <= 2 else None
            L = lap_hodge(dlo, dhi, dims[k])
            if k in (0, 3):
                M = reducir_cofactor(L)
                etiqueta = "L%d_red" % k
            else:
                M = L
                etiqueta = "L%d" % k
            cid = "lap_%s_%s" % (nombre.split("-")[0], etiqueta)
            casos.append({
                "id": cid,
                "grupo": "laplaciano",
                "tipo": "int",
                "M": M,
                "m": len(M),
                "n": len(M[0]),
                "objeto": nombre,
                "etiqueta": etiqueta,
            })
    # 600-celda: solo L_0 reducido (119 x 119)
    d1_600, n600 = construir_esqueleto_600()
    assert n600 == 120 and len(d1_600) == 120 and len(d1_600[0]) == 720
    L600 = lap_hodge(None, d1_600, n600)
    M600 = reducir_cofactor(L600)
    assert len(M600) == 119 and len(M600[0]) == 119
    casos.append({
        "id": "lap_600_L0_red",
        "grupo": "laplaciano",
        "tipo": "int",
        "M": M600,
        "m": 119,
        "n": 119,
        "objeto": "600-celda",
        "etiqueta": "L0_red",
    })
    return casos


# ---------------------------------------------------------------------------
# Rigideces enteras de 5, 16, 8 y 24-celda, matrices de P6 sin primitivar
# (las cadenas SNF de regresion de perfil_rigidez_politopos.py corresponden
# a estas filas; ver Enmienda 2 del preregistro) (4 casos)
# ---------------------------------------------------------------------------
def _rigideces_enteras():
    casos = []
    datos = [
        ("5-celda", rig_pol.vertices_5(), None),
        ("16-celda", rig_pol.vertices_16(), 2),
        ("8-celda", rig_pol.vertices_8(), 4),
        ("24-celda", rig_pol.vertices_24(), 4),
    ]
    for nombre, V, d2 in datos:
        E = rig_pol.aristas(V, d2)
        M = rig_pol.matriz_rigidez(V, E)
        cid = "rig_%s" % nombre.split("-")[0]
        casos.append({
            "id": cid,
            "grupo": "rigidez_int",
            "tipo": "int",
            "M": M,
            "m": len(M),
            "n": len(M[0]) if M else 0,
            "objeto": nombre,
            "V": len(V),
            "E": len(E),
        })
    return casos


# ---------------------------------------------------------------------------
# Rigideces de 600-celda en Z[phi], base y truncada en t=1/2 (2 casos)
# ---------------------------------------------------------------------------
def _filas_phi_desde_matriz(V, E):
    """Filas dispersas primitivas: dict col -> (a, b)."""
    filas = filas_rigidez_primitivas(V, E)
    out = []
    for r in filas:
        out.append({c: (v[0], v[1]) for c, v in sorted(r.items())})
    return out


def _rigideces_phi():
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    assert len(V6) == 120 and len(E6) == 720
    T6, E6t, nvf6 = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    assert len(T6) == 131 and len(E6t) == 750 and nvf6 == 30
    casos = []
    for cid, V, E in (("rig_600_base", V6, E6),
                      ("rig_600_trunc", T6, E6t)):
        filas = _filas_phi_desde_matriz(V, E)
        m = len(filas)
        n = 4 * len(V)
        assert m == len(E)
        casos.append({
            "id": cid,
            "grupo": "rigidez_phi",
            "tipo": "phi",
            "filas": filas,
            "m": m,
            "n": n,
            "V": V,
            "E": E,
            "objeto": "600-celda",
        })
    return casos


# ---------------------------------------------------------------------------
# Familia Z12(t) (6 casos)
# ---------------------------------------------------------------------------
def _chi_11(a):
    a %= 11
    if a == 0:
        return 0
    v = pow(a, 5, 11)
    if v == 1:
        return 1
    assert v == 10
    return -1


def matriz_hadamard_12():
    """H de orden 12 construida con el simbolo de Legendre mod 11."""
    Q = [[_chi_11(i - j) for j in range(11)] for i in range(11)]
    B = [[Q[i][j] - (1 if i == j else 0) for j in range(11)]
         for i in range(11)]
    H = [[1] * 12]
    for i in range(11):
        H.append([1] + B[i])
    # Verificacion exacta H H^T = 12 I
    for i in range(12):
        for j in range(12):
            s = 0
            for k in range(12):
                s += H[i][k] * H[j][k]
            assert s == (12 if i == j else 0)
    return H


def vector_h_12():
    H = matriz_hadamard_12()
    h = [H[i][11] for i in range(12)]
    assert all(x in (1, -1) for x in h)
    assert sum(x * x for x in h) == 12
    return h


def z12_racional(t):
    """Z12(t) = 12 I + (s(t)-1) h h^T con s(t) = (2t-1)^4."""
    t = Fraction(t)
    h = vector_h_12()
    s = (2 * t - 1) ** 4
    M = []
    for i in range(12):
        row = []
        for j in range(12):
            val = (12 if i == j else 0) + (s - 1) * h[i] * h[j]
            row.append(val)
        M.append(row)
    return M


def _z12_casos():
    casos = []
    h = vector_h_12()
    # t = 1/2: entero, rango 11
    t0 = Fraction(1, 2)
    M0f = z12_racional(t0)
    M0 = []
    for row in M0f:
        r = []
        for x in row:
            assert x.denominator == 1
            r.append(x.numerator)
        M0.append(r)
    casos.append({
        "id": "z12_half",
        "grupo": "z12",
        "tipo": "int",
        "M": M0,
        "m": 12,
        "n": 12,
        "k": 0,
        "t": t0,
        "M_racional": [[x.numerator, x.denominator] for row in M0f
                       for x in row],
    })
    for k in (4, 6, 8, 10, 12):
        t = Fraction(1, 2) + Fraction(1, 10 ** k)
        s = (2 * t - 1) ** 4
        assert s == Fraction(16, 10 ** (4 * k))
        D = Fraction(10 ** (4 * k), 16)
        assert D.denominator == 1
        D_int = D.numerator
        assert D_int * s == 1
        Mz = z12_racional(t)
        # A_k = D_k * Z12(t_k) debe ser entero
        M = []
        for i in range(12):
            row = []
            for j in range(12):
                val = D_int * Mz[i][j]
                assert val.denominator == 1
                row.append(val.numerator)
            M.append(row)
        # Formula cerrada A_k = 12 D_k I + (1-D_k) h h^T
        for i in range(12):
            for j in range(12):
                esperado = (12 * D_int if i == j else 0) + \
                    (1 - D_int) * h[i] * h[j]
                assert M[i][j] == esperado
        casos.append({
            "id": "z12_k%d" % k,
            "grupo": "z12",
            "tipo": "int",
            "M": M,
            "m": 12,
            "n": 12,
            "k": k,
            "t": t,
            "D": D_int,
            "M_racional": [[x.numerator, x.denominator] for row in Mz
                           for x in row],
        })
    return casos


# ---------------------------------------------------------------------------
# Ensamblaje
# ---------------------------------------------------------------------------
def construir_banco():
    """Devuelve la lista ordenada de los 29 casos exactos."""
    casos = []
    casos.extend(_laplacianos_politopos())
    casos.extend(_rigideces_enteras())
    casos.extend(_rigideces_phi())
    casos.extend(_z12_casos())
    assert len(casos) == 29, len(casos)
    ids = [c["id"] for c in casos]
    assert len(set(ids)) == 29
    return casos


def ids_banco():
    return [c["id"] for c in construir_banco()]


if __name__ == "__main__":
    banco = construir_banco()
    for c in banco:
        print("%-18s tipo=%s %4dx%-4d grupo=%s"
              % (c["id"], c["tipo"], c["m"], c["n"], c["grupo"]))
    print("casos=%d" % len(banco))

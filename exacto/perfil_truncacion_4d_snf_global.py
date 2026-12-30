#!/usr/bin/env python3
"""
perfil_truncacion_4d_snf_global.py — SNF global del par aureo 600/120
sobre Z[phi] (base y truncado en t = 1/2).

Python puro (int), cero floats, cero red, cero reloj, stdlib.

Z[phi], con phi^2 = phi + 1, es euclideo con la norma
N(a + b*phi) = a^2 + a*b - b^2.  Se implementa la division euclidea
exacta x = q*y + r con |N(r)| < |N(y)| (redondeo de los dos coeficientes
de x/y a enteros).  Sobre un dominio euclideo la SNF existe y es unica
salvo unidades; sus factores invariantes generan una cadena de ideales.

Algoritmo global:
  1. Extraccion de pivotes unidad (entradas con N = +-1) por operaciones
     de fila; cada pivote unidad aporta un factor igual a la escala C.
  2. Si no quedan unidades y toda la matriz activa es divisible por 2
     (primo inerte, N(2) = 4) o por pi = phi - 3 (primo ramificado,
     N(pi) = 5), se divide la matriz activa por ese primo y se multiplica
     la escala C.
  3. Si no hay divisor comun 2 ni pi, se resuelve el bloque residual con
     SNF euclidea densa (algoritmo de fila/columna con division euclidea y
     criterio de divisibilidad de la submatriz).  Este paso tambien detecta
     cualquier otro primo de torsion si existiera.

Verificaciones:
  - Cada factor se descompone como unidad * 2^a * pi^b: no hay otros
    primos de torsion en los cuatro objetos.
  - La cadena canonica 2^a * pi^b divide a la siguiente.
  - El numero de factores es rank_Q en cada objeto.
  - Las multiplicidades 2-adicas coinciden con perfil_local_2 (calculo
    local independiente sobre O/(2)) y las pi-adicas con rango_mod5 /
    rango_mod5_dual (calculo modal independiente).
  - El ensamblaje por alineacion de exponentes locales ordenados
    (2-adicos y pi-adicos) reproduce exactamente los factores globales.

Resultados (t = 1/2):
  base 600  : 1^285 | 2^181 | 4^3 | 4*pi
  trunc 600 : 1^308 | 2^193 | 4^5 | (8*pi)^2
  base 120  : 1^1112 | 2^88
  trunc 120 : 1^1118 | 2^88

Solo hay torsion en (2) y en (pi) = (phi - 3); la parte libre sobre
Z[phi] tiene rango s = E - rank_Q (250, 242, 0, 0).  La truncacion de la
600-celda cambia el factor pi de 4*pi a dos factores 8*pi, ademas de
anadir unidades y torsion 2-primaria; la de la 120-celda solo anade
unidades.  Es una identidad de modulos sobre Z[phi], no una lectura
geometrica ni una ley universal.
"""

from collections import Counter

from exacto.perfil_truncacion_4d import truncar_aureo
from exacto.perfil_truncacion_4d_p1f5 import construir_par
from exacto.perfil_truncacion_4d_clase5 import rango_mod5, rango_mod5_dual
from exacto.perfil_truncacion_4d_smith_phi import (
    filas_rigidez_primitivas,
    perfil_local_2,
)
from math import gcd


ZERO = (0, 0)
ONE = (1, 0)
PHI = (0, 1)
PI = (-3, 1)
CONJ_PI = (-2, -1)


# ---------------------------------------------------------------------------
# Aritmetica exacta en Z[phi]
# ---------------------------------------------------------------------------
def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def neg(x):
    return (-x[0], -x[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c + b * d, a * d + b * c + b * d)


def norm(x):
    a, b = x
    return a * a + a * b - b * b


def conj(x):
    a, b = x
    return (a + b, -b)


def is_unit(x):
    return abs(norm(x)) == 1


def unit_inv(x):
    n = norm(x)
    assert abs(n) == 1, x
    # conjugate(x) / norm(x) = norm(x) * conjugate(x)
    c = conj(x)
    return (n * c[0], n * c[1])


def round_div(p, q):
    assert q > 0, q
    if p >= 0:
        return (2 * p + q) // (2 * q)
    return -((2 * (-p) + q) // (2 * q))


def divmod_phi(x, y):
    """Division euclidea exacta en Z[phi]: x = q*y + r, |N(r)| < |N(y)|."""
    assert y != ZERO
    N = norm(y)
    prod = mul(x, conj(y))
    if N < 0:
        prod = neg(prod)
        D = -N
    else:
        D = N
    q = (round_div(prod[0], D), round_div(prod[1], D))
    r = sub(x, mul(q, y))
    assert abs(norm(r)) < D, (x, y, q, r, norm(r), D)
    return q, r


def div_exacto(x, y):
    q, r = divmod_phi(x, y)
    assert r == ZERO, (x, y, q, r)
    return q


def div2(x):
    a, b = x
    assert a % 2 == 0 and b % 2 == 0, x
    return (a // 2, b // 2)


def div_pi(x):
    y = mul(x, CONJ_PI)
    assert y[0] % 5 == 0 and y[1] % 5 == 0, (x, y)
    return (y[0] // 5, y[1] // 5)


def potencia_2(k):
    return (1 << k, 0)


def factor_canonico(a, b):
    """Elemento canonico 2^a * pi^b de Z[phi] salvo unidad."""
    x = potencia_2(a)
    for _ in range(b):
        x = mul(x, PI)
    return x


def descomponer(f):
    """f = unidad * 2^a * pi^b; devuelve (a, b, unidad)."""
    assert f != ZERO
    a = 0
    x = f
    while True:
        try:
            x = div2(x)
        except AssertionError:
            break
        a += 1
    b = 0
    while True:
        try:
            x = div_pi(x)
        except AssertionError:
            break
        b += 1
    assert is_unit(x), (f, a, b, x, norm(x))
    return a, b, x


def todos_divisibles(rows, active_rows, div):
    for i in active_rows:
        r = rows[i]
        for v in r.values():
            try:
                div(v)
            except AssertionError:
                return False
    return True


def fmt_factor(a, b):
    if a == 0 and b == 0:
        return "1"
    if a == 0:
        return "pi" if b == 1 else "pi^%d" % b
    coeff = str(1 << a)
    if b == 0:
        return coeff
    return "%s*pi" % coeff if b == 1 else "%s*pi^%d" % (coeff, b)


def fmt_cadena(comp):
    """comp: lista de pares (a,b) ordenada; agrupa consecutivos iguales."""
    partes = []
    i = 0
    while i < len(comp):
        j = i + 1
        while j < len(comp) and comp[j] == comp[i]:
            j += 1
        n = j - i
        f = fmt_factor(*comp[i])
        if n == 1:
            partes.append(f)
        elif "*" in f:
            partes.append("(%s)^%d" % (f, n))
        else:
            partes.append("%s^%d" % (f, n))
        i = j
    return " | ".join(partes) if partes else "0"


def fmt_polinomio(vals):
    terminos = []
    for k, v in enumerate(vals):
        if not v:
            continue
        if k == 0:
            terminos.append("%d" % v)
        elif k == 1:
            terminos.append("t" if v == 1 else "%dt" % v)
        else:
            terminos.append("t^%d" % k if v == 1 else "%dt^%d" % (v, k))
    return "+".join(terminos) if terminos else "0"


def fmt_coker(comp, libre):
    """Presentacion del conoker como modulo sobre Z[phi]."""
    partes = []
    if libre:
        partes.append("O^%d" % libre)
    i = 0
    while i < len(comp):
        j = i + 1
        while j < len(comp) and comp[j] == comp[i]:
            j += 1
        if comp[i] == (0, 0):
            i = j
            continue
        n = j - i
        f = fmt_factor(*comp[i])
        if n == 1:
            partes.append("O/(%s)" % f)
        else:
            partes.append("(O/(%s))^%d" % (f, n))
        i = j
    if not partes:
        return "0"
    return " (+) ".join(partes)


# ---------------------------------------------------------------------------
# SNF euclidea densa sobre Z[phi]
# ---------------------------------------------------------------------------
def dense_snf(matriz):
    """SNF euclidea determinista de una matriz sobre Z[phi].

    Devuelve la lista de elementos diagonales no nulos.  Usa division
    euclidea exacta con |N(r)| < |N(y)|; cada intercambio de fila/columna
    reduce estrictamente |N(pivote)|, por lo que termina.
    """
    m = len(matriz)
    if m == 0:
        return []
    n = len(matriz[0])
    mat = [[tuple(v) for v in row] for row in matriz]
    r = 0
    diag = []
    while r < m and r < n:
        piv = None
        best = None
        for i in range(r, m):
            row = mat[i]
            for j in range(r, n):
                v = row[j]
                if v != ZERO:
                    nv = abs(norm(v))
                    if best is None or nv < best:
                        best = nv
                        piv = (i, j)
        if piv is None:
            break
        i, j = piv
        if i != r:
            mat[r], mat[i] = mat[i], mat[r]
        if j != r:
            for row in mat:
                row[r], row[j] = row[j], row[r]
        while True:
            # 1) limpiar la columna r por debajo del pivote
            cambio = False
            for i in range(r + 1, m):
                if mat[i][r] != ZERO:
                    q, rem = divmod_phi(mat[i][r], mat[r][r])
                    rowi = mat[i]
                    rowr = mat[r]
                    for c in range(r, n):
                        if rowr[c] != ZERO:
                            rowi[c] = sub(rowi[c], mul(q, rowr[c]))
                    assert rowi[r] == rem
                    if mat[i][r] != ZERO:
                        mat[r], mat[i] = mat[i], mat[r]
                        cambio = True
                        break
            if cambio:
                continue
            # 2) limpiar la fila r a la derecha del pivote
            cambio = False
            for j in range(r + 1, n):
                if mat[r][j] != ZERO:
                    q, rem = divmod_phi(mat[r][j], mat[r][r])
                    for i in range(r, m):
                        if mat[i][r] != ZERO:
                            mat[i][j] = sub(mat[i][j],
                                            mul(q, mat[i][r]))
                    assert mat[r][j] == rem
                    if mat[r][j] != ZERO:
                        for row in mat:
                            row[r], row[j] = row[j], row[r]
                        cambio = True
                        break
            if cambio:
                continue
            # 3) el pivote debe dividir toda la submatriz
            d = mat[r][r]
            malo = None
            for i in range(r + 1, m):
                for j in range(r + 1, n):
                    v = mat[i][j]
                    if v != ZERO:
                        q, rem = divmod_phi(v, d)
                        if rem != ZERO:
                            malo = (i, j)
                            break
                if malo is not None:
                    break
            if malo is not None:
                i, j = malo
                rowr = mat[r]
                rowi = mat[i]
                for c in range(r, n):
                    rowr[c] = add(rowr[c], rowi[c])
                continue
            diag.append(d)
            r += 1
            break
    return diag


# ---------------------------------------------------------------------------
# SNF global sobre Z[phi]
# ---------------------------------------------------------------------------
def snf_global(filas, rank_q=None):
    rows = [{c: v for c, v in r.items()} for r in filas]
    active_rows = set(range(len(rows)))
    active_cols = set()
    for r in rows:
        active_cols.update(r.keys())
    C = ONE
    brutos = []
    etapas = []
    while True:
        pivotes = 0
        while True:
            mejor = None
            for i in active_rows:
                r = rows[i]
                if not r:
                    continue
                lr = len(r)
                for c, v in r.items():
                    if is_unit(v):
                        clave = (lr, i, c)
                        if mejor is None or clave < mejor[0]:
                            mejor = (clave, i, c, v)
            if mejor is None:
                break
            _, pi, pc, pv = mejor
            row = rows[pi]
            inv = unit_inv(pv)
            for c in list(row.keys()):
                nv = mul(inv, row[c])
                if nv == ZERO:
                    del row[c]
                else:
                    row[c] = nv
            assert row[pc] == ONE
            for i in active_rows:
                if i == pi:
                    continue
                r = rows[i]
                f = r.get(pc)
                if f is None:
                    continue
                for c, val in row.items():
                    nv = sub(r.get(c, ZERO), mul(f, val))
                    if nv == ZERO:
                        r.pop(c, None)
                    else:
                        r[c] = nv
                assert pc not in r
            active_rows.remove(pi)
            active_cols.discard(pc)
            rows[pi] = {}
            brutos.append(C)
            pivotes += 1
        if not any(rows[i] for i in active_rows):
            etapas.append((C, pivotes, "fin"))
            break
        if todos_divisibles(rows, active_rows, div2):
            for i in active_rows:
                r = rows[i]
                for c in list(r.keys()):
                    nv = div2(r[c])
                    if nv == ZERO:
                        del r[c]
                    else:
                        r[c] = nv
            etapas.append((C, pivotes, "divide 2"))
            C = mul(C, (2, 0))
            continue
        if todos_divisibles(rows, active_rows, div_pi):
            for i in active_rows:
                r = rows[i]
                for c in list(r.keys()):
                    nv = div_pi(r[c])
                    if nv == ZERO:
                        del r[c]
                    else:
                        r[c] = nv
            etapas.append((C, pivotes, "divide pi"))
            C = mul(C, PI)
            continue
        ar = sorted(active_rows)
        ac = sorted(active_cols)
        mat = [[rows[i].get(c, ZERO) for c in ac] for i in ar]
        diag = dense_snf(mat)
        for d in diag:
            brutos.append(mul(C, d))
        etapas.append((C, pivotes,
                       "denso %dx%d rango=%d" % (len(ar), len(ac), len(diag))))
        break
    if rank_q is not None:
        assert len(brutos) == rank_q, (len(brutos), rank_q)
    comp = []
    for f in brutos:
        a, b, u = descomponer(f)
        canon = factor_canonico(a, b)
        assert mul(u, canon) == f
        comp.append((a, b))
    for k in range(len(comp) - 1):
        a, b = comp[k]
        c, d = comp[k + 1]
        assert a <= c and b <= d, (k, comp[k], comp[k + 1])
    return comp, etapas


def snf_global_auto(filas):
    """SNF global sobre Z[phi] sin recibir el rango de antemano."""
    comp, etapas = snf_global(filas, None)
    return comp, etapas


def ensamblar_desde_locales(exp2, exppi):
    assert len(exp2) == len(exppi)
    return list(zip(exp2, exppi))


# ---------------------------------------------------------------------------
# Verificaciones y presentacion
# ---------------------------------------------------------------------------
def prueba_euclidea():
    print("[0] Division euclidea en Z[phi] (casos fijos y cotas de norma)")
    casos = [
        ((5, 0), (2, 0)),
        ((0, 0), PI),
        ((1, 1), PI),
        ((10, -5), (2, 1)),
        ((-7, 3), (-3, 2)),
        ((123456789, -987654321), (314159, 271828)),
        ((-123456789, 987654321), (314159, -271828)),
    ]
    for x, y in casos:
        q, r = divmod_phi(x, y)
        assert add(mul(q, y), r) == x
        assert abs(norm(r)) < abs(norm(y))
        print("  (%d + %d*phi) / (%d + %d*phi): q=(%d,%d) "
              "|N(r)|=%d < |N(y)|=%d"
              % (x[0], x[1], y[0], y[1], q[0], q[1],
                 abs(norm(r)), abs(norm(y))))
    # La SNF densa sobre matrices sencillas de Z[phi]:
    # diag(2, pi) NO es SNF porque 2 y pi son primos distintos: la SNF es
    # [1, 2*pi] (salvo unidades).  [[1, phi],[0,1]] tiene SNF [1, 1];
    # [[2, pi],[pi, 0]] tiene determinante -pi^2 y gcd de entradas 1,
    # luego SNF = [1, pi^2] (salvo unidad).
    d1 = dense_snf([[(2, 0), ZERO], [ZERO, PI]])
    assert len(d1) == 2
    assert is_unit(d1[0])
    assert is_unit(div_exacto(d1[1], mul((2, 0), PI)))
    M = [[ONE, PHI], [ZERO, ONE]]
    d2 = dense_snf(M)
    assert len(d2) == 2 and all(is_unit(x) for x in d2)
    M2 = [[(2, 0), PI], [PI, ZERO]]
    d3 = dense_snf(M2)
    assert len(d3) == 2
    assert is_unit(d3[0])
    assert is_unit(div_exacto(d3[1], mul(PI, PI)))
    # Primo ajeno a (2) y (pi): diag(2, 3) tiene SNF [1, 6] y la
    # descomposicion debe rechazar el 3 residual (N(3) = 9, no unidad).
    d4 = dense_snf([[(2, 0), ZERO], [ZERO, (3, 0)]])
    assert len(d4) == 2 and is_unit(d4[0])
    try:
        descomponer(d4[1])
    except AssertionError:
        pass
    else:
        raise AssertionError("descomponer acepto un primo ajeno")
    print("  division exacta y SNF densa verificadas en casos fijos;")
    print("  deteccion negativa de primo ajeno (diag(2,3) -> [1,6]) OK.")


def tarea_1():
    print("\n[1] SNF global sobre Z[phi] (t = 1/2)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    piezas = [
        ("base 600", V6, E6, 470),
        ("trunc 600", T6, E6t, 508),
        ("base 120", W12, E12, 1200),
        ("trunc 120", T12, E12t, 1206),
    ]
    esperado = {
        "base 600": {"v2": [285, 181, 4, 0], "vpi": [469, 1]},
        "trunc 600": {"v2": [308, 193, 5, 2], "vpi": [506, 2]},
        "base 120": {"v2": [1112, 88, 0, 0], "vpi": [1200, 0]},
        "trunc 120": {"v2": [1118, 88, 0, 0], "vpi": [1206, 0]},
    }
    resultados = {}
    for nombre, M, E, rank_q in piezas:
        filas = filas_rigidez_primitivas(M, E)
        comp, etapas = snf_global(filas, rank_q)
        v2 = [0, 0, 0, 0]
        vpi = [0, 0]
        for a, b in comp:
            assert a < 4 and b < 2, (nombre, a, b)
            v2[a] += 1
            vpi[b] += 1
        assert v2 == esperado[nombre]["v2"], (nombre, v2)
        assert vpi == esperado[nombre]["vpi"], (nombre, vpi)
        # contraste local independiente en (2)
        loc2 = perfil_local_2(filas, K=4)
        assert loc2 == v2, (nombre, loc2, v2)
        # contraste modal independiente en (pi)
        for i, j in E:
            gi = 0
            for k in range(4):
                gi = gcd(gi, gcd(abs(M[i][k][0] - M[j][k][0]),
                                 abs(M[i][k][1] - M[j][k][1])))
            assert gi % 5 != 0, (nombre, i, j, gi)
        r5 = rango_mod5(M, E)
        dual5 = rango_mod5_dual(M, E)
        assert r5 == vpi[0], (nombre, r5, vpi[0])
        assert dual5 == 2 * vpi[0] + vpi[1], (nombre, dual5)
        # ensamblaje por alineacion de exponentes locales ordenados
        exps2 = []
        expp = []
        for k in range(4):
            exps2.extend([k] * v2[k])
        for k in range(2):
            expp.extend([k] * vpi[k])
        ens = ensamblar_desde_locales(exps2, expp)
        assert ens == comp, (nombre, "ensamblaje distinto")
        libre = len(E) - rank_q
        resultados[nombre] = {
            "comp": comp,
            "v2": v2,
            "vpi": vpi,
            "libre": libre,
            "etapas": etapas,
            "V": len(M),
            "E": len(E),
            "rank": rank_q,
        }
        print("  %-9s V=%3d E=%4d rank=%4d libre=%3d  cadena: %s"
              % (nombre, len(M), len(E), rank_q, libre, fmt_cadena(comp)))
        for C, piv, accion in etapas:
            print("             etapa C=%s: pivotes unidad=%d -> %s"
                  % (fmt_factor(*descomponer(C)[:2]), piv, accion))
        print("             Z_2  = %s ; Z_pi = %s"
              % (fmt_polinomio(v2), fmt_polinomio(vpi)))
        print("             coker_O = %s"
              % fmt_coker(comp, libre))
        print("             locales: 2-adico=%s (perfil_local_2 OK), "
              "pi-adico=%s (rango_mod5/dual OK)"
              % (v2, vpi))
        print("             ensamblaje alineado local=global: OK")
    print("  Cadena de ideales, descomposicion sin otros primos y rango "
          "verificados en los 4 objetos.")
    return resultados


def tarea_2(resultados):
    print("\n[2] Cierre global y diferencias de truncacion")
    b6 = resultados["base 600"]
    t6 = resultados["trunc 600"]
    b12 = resultados["base 120"]
    t12 = resultados["trunc 120"]
    for nombre in ("base 600", "trunc 600", "base 120", "trunc 120"):
        r = resultados[nombre]
        assert sum(r["v2"]) == r["rank"]
        assert sum(r["vpi"]) == r["rank"]
    print("  base 600  -> trunc 600: rank %d -> %d, libre %d -> %d"
          % (b6["rank"], t6["rank"], b6["libre"], t6["libre"]))
    print("    Delta v_2  = %s"
          % [t6["v2"][k] - b6["v2"][k] for k in range(4)])
    print("    Delta v_pi = %s"
          % [t6["vpi"][k] - b6["vpi"][k] for k in range(2)])
    assert [t6["v2"][k] - b6["v2"][k] for k in range(4)] == [23, 12, 1, 2]
    assert [t6["vpi"][k] - b6["vpi"][k] for k in range(2)] == [37, 1]
    print("  base 120  -> trunc 120: rank %d -> %d, libre %d -> %d"
          % (b12["rank"], t12["rank"], b12["libre"], t12["libre"]))
    print("    Delta v_2  = %s"
          % [t12["v2"][k] - b12["v2"][k] for k in range(4)])
    print("    Delta v_pi = %s"
          % [t12["vpi"][k] - b12["vpi"][k] for k in range(2)])
    assert [t12["v2"][k] - b12["v2"][k] for k in range(4)] == [6, 0, 0, 0]
    assert [t12["vpi"][k] - b12["vpi"][k] for k in range(2)] == [6, 0]
    print("  Cambio de cadena global en 600:")
    print("    base : 4*pi (1 factor)  ->  trunc : (8*pi)^2 (2 factores)")
    print("    El factor 4*pi no es sumando directo; cambian simultaneamente")
    print("    multiplicidades 2-adicas y pi-adicas.  En 120 solo hay")
    print("    +6 unidades y los 88 factores 2 se conservan.")
    c6_base = Counter(b6["comp"])
    c6_trunc = Counter(t6["comp"])
    print("    multiconjunto base 600 : %s" % sorted(c6_base.items()))
    print("    multiconjunto trunc 600: %s" % sorted(c6_trunc.items()))
    c12_base = Counter(b12["comp"])
    c12_trunc = Counter(t12["comp"])
    assert c12_base[(1, 0)] == 88 and c12_trunc[(1, 0)] == 88
    assert c12_trunc[(0, 0)] - c12_base[(0, 0)] == 6
    assert set(c6_base) == {(0, 0), (1, 0), (2, 0), (2, 1)}
    assert set(c6_trunc) == {(0, 0), (1, 0), (2, 0), (3, 1)}
    print("  Solo primos de torsion: (2) y (pi) = (phi - 3).")
    print("  Cierre global: no hay otros primos de torsion en los 4 objetos.")


def main():
    print("perfil_truncacion_4d_snf_global.py — SNF global del par aureo")
    print("=" * 72)
    prueba_euclidea()
    resultados = tarea_1()
    tarea_2(resultados)
    print("\nTODO OK: perfil_truncacion_4d_snf_global.py")


if __name__ == "__main__":
    main()

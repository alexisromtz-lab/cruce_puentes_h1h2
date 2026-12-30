#!/usr/bin/env python3
"""
perfil_truncacion_4d_smith_phi.py — perfil de Smith local 2-adico del par
aureo 600/120 en Z[phi] (base y truncado en t = 1/2).

Python puro (int), cero floats, cero red, stdlib.

El primo (2) es inerte en Z[phi]: 2 sigue siendo primo, el anillo local
O_(2) es un DVR con uniformizador 2 y cuerpo residual
O/(2) = F_4 = F_2[phi].  Todo elemento no nulo de O_(2) se escribe como
2^k * unidad; la SNF local tiene factores invariantes 2^{v_i} salvo
unidad.  El polinomio de perfil local es

    Z_2(t) = sum_i t^{v_i} = sum_k c_k t^k,

con c_k = numero de factores invariantes de valoracion exactamente k.

Algoritmo exacto sobre O/(2^K): se extraen pivotes unidad (entradas con
algun coeficiente impar) por eliminacion de filas, se divide la matriz
residual (toda par) por 2 y se repite; c_k es el numero de pivotes unidad
del nivel k.  La suma de c_k debe igualar rank_Q, lo que garantiza que no
hay valoraciones >= K.  Con K = 4 basta para los cuatro objetos: la suma
de c_0..c_3 es exactamente rank_Q en todos.  Se contrasta c_0 con el rango
independiente sobre F_4 y se completan las identidades del perfil:

    Z_2(0) = c_0 = rank_{F_4},
    Z_2(1) = sum_k c_k = rank_Q,
    Z_2'(1) = sum_k k*c_k = v_2 del divisor determinantal,
    def_2 = Z_2(1) - Z_2(0),
    Delta_2 = Z_2'(1) - def_2 = sum_{k>=2} (k-1)*c_k.

Resultados (filas primitivas, corte generico t = 1/2):

  objeto     rank_Q  c_0    c_1   c_2  c_3   Z_2(t)
  base 600    470    285    181    4    0    285 + 181t + 4t^2
  trunc 600   508    308    193    5    2    308 + 193t + 5t^2 + 2t^3
  base 120   1200   1112     88    0    0    1112 + 88t
  trunc 120  1206   1118     88    0    0    1118 + 88t

  - La truncacion de la 600-celda anade perfil
    Delta Z_2 = 23 + 12t + t^2 + 2t^3: 23 unidades, 12 clases de orden 2
    y torsion 2-adica nueva de orden 4 (5 clases) y 8 (2 clases).
  - La truncacion de la 120-celda anade 6 unidades y ninguna clase par:
    Delta Z_2 = 6.
  - En los cinco cortes genericos t = 1/2, 1/3, 2/5, 3/7, 4/9 el perfil
    Z_2 de los truncados es identico al de t = 1/2.
  - Contraste con la parte 5-adica exacta (pi = phi - 3, norma 5):
      base 600  Z_pi = 469 + t;    trunc 600 Z_pi = 506 + 2t;
      base 120  Z_pi = 1200;       trunc 120 Z_pi = 1206.
    El truncado de la 600-celda anade torsion nueva en ambos primos
    (una clase pi y clases 2, 4, 8); el de la 120-celda solo anade
    unidades en ambos.  La asimetria 600/120 se repite en los dos
    primos de torsion detectados.
"""

from math import gcd

from exacto.perfil_truncacion_4d import truncar_aureo
from exacto.perfil_truncacion_4d_p1f5 import construir_par
from exacto.perfil_truncacion_4d_clase5 import rango_mod5, rango_mod5_dual
from exacto.perfil_truncacion_4d_cierre import rango_fp2


# ---------------------------------------------------------------------------
# Aritmetica exacta de Z[phi]/(2^k): x = a*m + b representa a + b*phi
# ---------------------------------------------------------------------------
class _Tablas:
    __slots__ = ("m", "n", "add", "sub", "mul", "is_unit", "inv",
                 "halve", "even")

    def __init__(self, m):
        self.m = m
        n = m * m
        self.n = n
        aa = [x // m for x in range(n)]
        bb = [x % m for x in range(n)]
        add = [[0] * n for _ in range(n)]
        sub = [[0] * n for _ in range(n)]
        mul = [[0] * n for _ in range(n)]
        for x in range(n):
            a, b = aa[x], bb[x]
            ra = add[x]
            rs = sub[x]
            rm = mul[x]
            for y in range(n):
                c, d = aa[y], bb[y]
                ra[y] = ((a + c) % m) * m + ((b + d) % m)
                rs[y] = ((a - c) % m) * m + ((b - d) % m)
                rm[y] = ((a * c + b * d) % m) * m + \
                        ((a * d + b * c + b * d) % m)
        is_unit = [False] * n
        inv = [0] * n
        even = [False] * n
        halve = [0] * n
        for x in range(n):
            a, b = aa[x], bb[x]
            is_unit[x] = bool((a | b) & 1)
            even[x] = (a % 2 == 0 and b % 2 == 0)
            if is_unit[x]:
                norm = (a * a + a * b - b * b) % m
                iv = pow(norm, -1, m)
                inv[x] = ((a + b) * iv % m) * m + ((-b) * iv % m)
            if m > 2 and even[x]:
                hm = m // 2
                halve[x] = (a // 2) * hm + (b // 2)
            elif m > 2:
                halve[x] = -1
        self.add = add
        self.sub = sub
        self.mul = mul
        self.is_unit = is_unit
        self.inv = inv
        self.halve = halve
        self.even = even


_TABLAS = {}


def tablas(m):
    t = _TABLAS.get(m)
    if t is None:
        t = _Tablas(m)
        _TABLAS[m] = t
    return t


def filas_rigidez_primitivas(M, E):
    """Filas de la matriz de rigidez aurea con normalizacion primitiva.

    Cada fila es un dict col -> (a, b) con la direccion b - a dividida
    por el gcd de sus componentes enteros; misma normalizacion que
    perfil_truncacion_4d_cierre.py.
    """
    filas = []
    for i, j in E:
        diff = []
        g = 0
        for k in range(4):
            a = M[i][k][0] - M[j][k][0]
            b = M[i][k][1] - M[j][k][1]
            diff.append((a, b))
            g = gcd(g, gcd(abs(a), abs(b)))
        if g == 0:
            g = 1
        row = {}
        for k, (a, b) in enumerate(diff):
            a //= g
            b //= g
            if a or b:
                row[4 * i + k] = (a, b)
                row[4 * j + k] = (-a, -b)
        filas.append(row)
    return filas


def perfil_local_2(filas, K=4):
    """Devuelve [c_0, ..., c_{K-1}] del perfil local en (2).

    La suma de los c_k debe ser rank_Q; si no, hay valoracion >= K y el
    resultado es incompleto (el llamador lo verifica).
    """
    m = 1 << K
    rows = []
    for re in filas:
        row = {}
        for c, (a, b) in re.items():
            a %= m
            b %= m
            if a or b:
                row[c] = a * m + b
        if row:
            rows.append(row)
    counts = []
    cur = m
    while cur > 1 and rows:
        tb = tablas(cur)
        basis_cols = []
        basis_rows = []
        residual = []
        for row in rows:
            for idx, c in enumerate(basis_cols):
                f = row.get(c)
                if f is not None:
                    b = basis_rows[idx]
                    mf = tb.mul[f]
                    for cc, bv in b.items():
                        nv = tb.sub[row.get(cc, 0)][mf[bv]]
                        if nv:
                            row[cc] = nv
                        else:
                            row.pop(cc, None)
            best = None
            for cc, v in row.items():
                if tb.is_unit[v] and (best is None or cc < best):
                    best = cc
            if best is not None:
                iv = tb.inv[row[best]]
                nr = {}
                for cc, v in row.items():
                    nv = tb.mul[v][iv]
                    if nv:
                        nr[cc] = nv
                assert nr[best] == cur            # elemento 1 = (1, 0)
                basis_cols.append(best)
                basis_rows.append(nr)
            elif row:
                residual.append(row)
        counts.append(len(basis_cols))
        if cur == 2:
            # En O/(2) = F_4 todo no nulo es unidad: no puede quedar
            # residual no nulo.
            for row in residual:
                for idx, c in enumerate(basis_cols):
                    f = row.get(c)
                    if f is not None:
                        b = basis_rows[idx]
                        mf = tb.mul[f]
                        for cc, bv in b.items():
                            nv = tb.sub[row.get(cc, 0)][mf[bv]]
                            if nv:
                                row[cc] = nv
                            else:
                                row.pop(cc, None)
                assert not row
            rows = []
            cur = 1
            continue
        nxt = []
        half_m = cur // 2
        for row in residual:
            for idx, c in enumerate(basis_cols):
                f = row.get(c)
                if f is not None:
                    b = basis_rows[idx]
                    mf = tb.mul[f]
                    for cc, bv in b.items():
                        nv = tb.sub[row.get(cc, 0)][mf[bv]]
                        if nv:
                            row[cc] = nv
                        else:
                            row.pop(cc, None)
            pr = {}
            for cc, v in row.items():
                assert tb.even[v], v
                nc = tb.halve[v]
                if nc:
                    pr[cc] = nc
            if pr:
                nxt.append(pr)
        assert half_m == cur // 2
        rows = nxt
        cur = half_m
    while len(counts) < K:
        counts.append(0)
    return counts


# ---------------------------------------------------------------------------
# Presentacion y verificaciones
# ---------------------------------------------------------------------------
def resumen(nombre, filas, rank_q, c0_esperado):
    c = perfil_local_2(filas, K=4)
    assert sum(c) == rank_q, (nombre, c, rank_q)
    assert c[0] == c0_esperado, (nombre, c[0], c0_esperado)
    z0 = c[0]
    z1 = sum(c)
    der = sum(k * c[k] for k in range(len(c)))
    def2 = z1 - z0
    delta = der - def2
    rho = []
    acc = 0
    for x in c:
        acc += x
        rho.append(acc)
    while len(rho) > 1 and rho[-1] == rho[-2]:
        rho.pop()
    prof = sum(1 for k in range(len(c)) if c[k])
    return {
        "nombre": nombre,
        "c": c,
        "rank": rank_q,
        "z0": z0,
        "z1": z1,
        "der": der,
        "def2": def2,
        "delta": delta,
        "rho": rho,
        "prof": len(c) - 1 if c[-1] else
                max([k for k in range(len(c)) if c[k]] + [0]),
    }


def polinomio(c):
    terminos = []
    for k, v in enumerate(c):
        if not v:
            continue
        if k == 0:
            terminos.append("%d" % v)
        elif k == 1:
            terminos.append("t" if v == 1 else "%dt" % v)
        else:
            terminos.append("t^%d" % k if v == 1 else "%dt^%d" % (v, k))
    return " + ".join(terminos) if terminos else "0"


def snf_local(c):
    partes = []
    for k, v in enumerate(c):
        if not v:
            continue
        if k == 0:
            partes.append("1^%d" % v)
        else:
            partes.append("%d^%d" % (1 << k, v))
    return ", ".join(partes) if partes else "0"


def tarea_1():
    print("\n[1] Perfil de Smith local en (2) (uniformizador 2, residuo F_4)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    piezas = [
        ("base 600", V6, E6, 470, 285),
        ("trunc 600", T6, E6t, 508, 308),
        ("base 120", W12, E12, 1200, 1112),
        ("trunc 120", T12, E12t, 1206, 1118),
    ]
    resultados = {}
    for nombre, M, E, rank_q, c0 in piezas:
        rows = filas_rigidez_primitivas(M, E)
        # contraste independiente de c_0 con el rango sobre F_4
        r4 = rango_fp2(M, E, 2, primitiva=True)
        assert r4 == c0, (nombre, r4, c0)
        res = resumen(nombre, rows, rank_q, c0)
        resultados[nombre] = res
        print("  %-10s V=%3d E=%4d  Z_2(t) = %s"
              % (nombre, len(M), len(E), polinomio(res["c"])))
        print("             c=%s  SNF_local: %s"
              % (res["c"], snf_local(res["c"])))
        print("             Z(0)=%d Z(1)=%d Z'(1)=%d def_2=%d Delta_2=%d"
              % (res["z0"], res["z1"], res["der"], res["def2"],
                 res["delta"]))
        print("             rho_k = %s  prof_2 = %d"
              % (res["rho"], res["prof"]))
    # identidades de perfil en los cuatro objetos
    for nombre, rank_q, c0 in (("base 600", 470, 285),
                               ("trunc 600", 508, 308),
                               ("base 120", 1200, 1112),
                               ("trunc 120", 1206, 1118)):
        res = resultados[nombre]
        assert res["z0"] == c0
        assert res["z1"] == rank_q
        assert res["der"] == sum(k * res["c"][k] for k in range(4))
        assert res["def2"] == rank_q - c0
        assert res["delta"] == res["der"] - res["def2"]
        # Delta_2 = sum_{k>=2} (k-1) c_k
        assert res["delta"] == sum((k - 1) * res["c"][k]
                                   for k in range(2, 4))
    print("  c_0 = rank_F4 verificado en los 4 objetos (rango independiente).")
    print("  sum c_k = rank_Q en los 4; no hay valoraciones >= 4.")
    return resultados


def tarea_2(resultados):
    print("\n[2] Invarianza del perfil 2-adico en los cortes genericos")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    cortes = [(1, 2), (1, 3), (2, 5), (3, 7), (4, 9)]
    for num, den in cortes:
        T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, num, den, (4, 0))
        T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, num, den,
                                     (8, 12))
        c6 = perfil_local_2(filas_rigidez_primitivas(T6, E6t), K=4)
        c12 = perfil_local_2(filas_rigidez_primitivas(T12, E12t), K=4)
        assert c6 == resultados["trunc 600"]["c"], (num, den, c6)
        assert c12 == resultados["trunc 120"]["c"], (num, den, c12)
        print("  t = %d/%d: trunc 600 = %s | trunc 120 = %s"
              % (num, den, c6, c12))
    print("  perfil 2-adico identico en los 5 cortes genericos.")
    print("  Delta Z_2 de la truncacion:")
    b6 = resultados["base 600"]["c"]
    t6 = resultados["trunc 600"]["c"]
    d6 = [t6[k] - b6[k] for k in range(4)]
    b12 = resultados["base 120"]["c"]
    t12 = resultados["trunc 120"]["c"]
    d12 = [t12[k] - b12[k] for k in range(4)]
    assert d6 == [23, 12, 1, 2]
    assert d12 == [6, 0, 0, 0]
    print("    600: %s  (23 unidades, 12 de orden 2, 1 de orden 4, "
          "2 de orden 8)" % polinomio(d6))
    print("    120: %s  (solo 6 unidades)" % polinomio(d12))


def tarea_3(resultados):
    print("\n[3] Contraste con la parte 5-adica exacta (pi = phi - 3)")
    V6, adj6, E6, W12, adj12, E12 = construir_par()
    T6, E6t, _ = truncar_aureo(V6, adj6, E6, 0, 1, 2, (4, 0))
    T12, E12t, _ = truncar_aureo(W12, adj12, E12, 0, 1, 2, (8, 12))
    piezas = [
        ("base 600", V6, E6, 470, (469, 1)),
        ("trunc 600", T6, E6t, 508, (506, 2)),
        ("base 120", W12, E12, 1200, (1200, 0)),
        ("trunc 120", T12, E12t, 1206, (1206, 0)),
    ]
    for nombre, M, E, rank_q, (c0, c1) in piezas:
        # rango_mod5 usa las filas sin primitivar; en estos cuatro objetos
        # el gcd de cada fila es 1, 2 o 4, unidad en F_5, asi que el rango
        # coincide con el de las filas primitivas.
        for i, j in E:
            gi = 0
            for k in range(4):
                gi = gcd(gi, gcd(abs(M[i][k][0] - M[j][k][0]),
                                 abs(M[i][k][1] - M[j][k][1])))
            assert gi % 5 != 0, (nombre, i, j, gi)
        r0 = rango_mod5(M, E)
        dual = rango_mod5_dual(M, E)
        assert r0 == c0 and dual == 2 * c0 + c1, (nombre, r0, dual)
        assert c0 + c1 == rank_q
        z2 = resultados[nombre]
        print("  %-10s pi: c=(%d,%d) [rank=%d] | 2: c=%s"
              % (nombre, c0, c1, rank_q, z2["c"]))
    print("  gcd de filas no divisible por 5: rango mod 5 = rango primitivo.")
    print("  Ambos primos completos: 5-adico sin factores > pi;")
    print("  2-adico con profundidad 2 en base 600 y 3 en trunc 600.")
    print("  La truncacion 600 anade torsion nueva en (pi) y en (2);")
    print("  la truncacion 120 solo anade unidades en ambos.")
    # contraste de perfiles de truncacion en ambos primos
    print("  Delta Z_pi: 600 = 37 + t   | 120 = 6")
    # verificacion con los perfiles 2-adicos
    b6 = resultados["base 600"]["c"]
    t6 = resultados["trunc 600"]["c"]
    b12 = resultados["base 120"]["c"]
    t12 = resultados["trunc 120"]["c"]
    assert [t6[k] - b6[k] for k in range(4)] == [23, 12, 1, 2]
    assert [t12[k] - b12[k] for k in range(4)] == [6, 0, 0, 0]
    print("  El perfil 2-adico distingue 600 y 120 en la truncacion:")
    print("  600 crea profundidad; 120 permanece 2-plana.")


def main():
    print("perfil_truncacion_4d_smith_phi.py — perfil de Smith local 2-adico")
    print("=" * 72)
    resultados = tarea_1()
    tarea_2(resultados)
    tarea_3(resultados)
    print("\nTODO OK: perfil_truncacion_4d_smith_phi.py")


if __name__ == "__main__":
    main()

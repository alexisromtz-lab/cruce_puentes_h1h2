#!/usr/bin/env python3
"""
perfil_truncacion_5d6d_racional.py — P2: politopos racionales 5D y 6D
(control Z), rigidez primitiva, truncacion de un vertice en t = 1/2, rango
exacto, SNF entera y contraste de perfiles locales 2-adico y 5-adico.

Python puro (int/Fraction), cero floats, cero red, cero reloj, stdlib.

Objetos preregistrados (NOTA_PROYECCION_DIMENSIONES.md P2):
  - d = 5: 5-cubo, 5-ortoplex, 5-demicubo (regulares, coordenadas enteras
    en Z^5) y 5-simplex coordenado (vertices 0, e_1, ..., e_5: simplex
    combinatorio NO regular; control adicional explicito).
  - d = 6: 6-cubo, 6-ortoplex, 6-demicubo (regulares, coordenadas enteras
    en Z^6) y 6-simplex coordenado (NO regular; control adicional).

Nota de geometria exacta: el simplex regular de dimension 5 no admite
coordenadas racionales en R^5 (el complemento ortogonal de (1,1,1,1,1,1)
en R^6 no es isometrico sobre Q a I_5 por cancelacion de Witt) y el de
dimension 6 tampoco (determinante de Gram 7*(L/2)^6 no es cuadrado en Q).
Por eso los simplices de esta corrida son los coordenados (0, e_i), no
regulares; el resto de objetos si son regulares.

Matriz de rigidez: filas primitivas (direccion de arista dividida por el
gcd de sus componentes enteras). Truncacion de un vertice v en t = 1/2:
se elimina v, se anaden los puntos de corte de sus aristas incidentes y
las aristas de la figura de vertice (distancia minima exacta entre los
vecinos de v).

Preguntas preregistradas:
  1. ?La torsion 2-primaria de los 4-politopos racionales sobrevive en
     d = 5, 6, o aparecen primos impares nuevos?
  2. ?La cadena SNF primitiva es invariante del corte racional t (H2)?
  3. ?Se conserva la profundidad 2-adica maxima al truncar (H3)?

Criterio de refutacion: la aparicion de un primo impar en un objeto
regular racional de dimension 5 o 6, o la dependencia del corte de una
SNF primitiva, refuta cualquier extrapolacion ingenua de H2/H3 a toda
dimension.

El script calcula la SNF entera exacta (sin suponer que los factores solo
tengan primos 2 y 5), factoriza los factores invariantes y reporta el
soporte de primos de cada objeto. Cualquier primo impar se imprime y se
clasifica como hallazgo/refutacion en la lectura [2]; la seccion [4] es
solo el sello de regresion de los valores obtenidos en este corte.
"""

from itertools import product
from math import gcd, isqrt

from exacto.perfil_truncacion_h3_phi import (
    filas_rigidez_primitivas_d,
    truncar_d,
    z_d2,
)
from exacto.perfil_truncacion_4d_snf_global import (
    dense_snf,
    div_exacto,
    fmt_polinomio,
    is_unit,
    norm,
)
from exacto.perfil_truncacion_4d_smith_phi import perfil_local_2
from exacto.perfil_truncacion_4d_clase5 import _eliminar_f5


# ---------------------------------------------------------------------------
# Geometria exacta en Z^d (pares (a, 0) para reutilizar la infraestructura)
# ---------------------------------------------------------------------------
def _punto(coords):
    return tuple((x, 0) for x in coords)


def vertices_simplex_coord(d):
    ceros = (0,) * d
    V = [_punto(ceros)]
    for i in range(d):
        c = [0] * d
        c[i] = 1
        V.append(_punto(c))
    n = len(V)
    E = [(i, j) for i in range(n) for j in range(i + 1, n)]
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return V, adj, E


def vertices_cubo(d):
    V = [_punto(v) for v in product((0, 1), repeat=d)]
    n = len(V)
    E = []
    for i in range(n):
        for j in range(i + 1, n):
            dif = sum(1 for k in range(d) if V[i][k] != V[j][k])
            if dif == 1:
                E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return V, adj, E


def vertices_ortoplex(d):
    V = []
    for i in range(d):
        for s in (1, -1):
            c = [0] * d
            c[i] = s
            V.append(_punto(c))
    n = len(V)
    E = []
    for i in range(n):
        for j in range(i + 1, n):
            if z_d2(V[i], V[j], d) == (2, 0):
                E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return V, adj, E


def vertices_demicubo(d):
    V = []
    for s in product((1, -1), repeat=d):
        if sum(1 for x in s if x == -1) % 2 == 0:
            V.append(_punto(s))
    n = len(V)
    E = []
    for i in range(n):
        for j in range(i + 1, n):
            if z_d2(V[i], V[j], d) == (8, 0):
                E.append((i, j))
    adj = [set() for _ in range(n)]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    return V, adj, E


def construir_objeto(d, tipo):
    if tipo == "simplex_coord":
        return vertices_simplex_coord(d)
    if tipo == "cubo":
        return vertices_cubo(d)
    if tipo == "ortoplex":
        return vertices_ortoplex(d)
    if tipo == "demicubo":
        return vertices_demicubo(d)
    raise ValueError(tipo)


# ---------------------------------------------------------------------------
# Rango exacto sobre Q de una matriz entera dispersa
# ---------------------------------------------------------------------------
def rango_Q_entero(filas, nv, d):
    """Rango sobre Q por eliminacion entera fraccion-libre (exacta)."""
    A = []
    for row in filas:
        r = {}
        for c, (a, b) in row.items():
            assert b == 0, (c, a, b)
            if a:
                r[c] = a
        if r:
            A.append(r)
    m = len(A)
    ncol = d * nv
    r = 0
    for c in range(ncol):
        piv = None
        for i in range(r, m):
            if c in A[i]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pr = A[r]
        g = 0
        for v in pr.values():
            g = gcd(g, abs(v))
        if g > 1:
            pr = {cc: v // g for cc, v in pr.items()}
            A[r] = pr
        pv = pr[c]
        for i in range(r + 1, m):
            row = A[i]
            a = row.get(c, 0)
            if not a:
                continue
            new = {}
            for cc, v in row.items():
                val = pv * v
                if cc in pr:
                    val -= a * pr[cc]
                if val:
                    new[cc] = val
            for cc, v in pr.items():
                if cc not in row:
                    val = -a * v
                    if val:
                        new[cc] = val
            if new:
                g = 0
                for v in new.values():
                    g = gcd(g, abs(v))
                if g > 1:
                    new = {cc: v // g for cc, v in new.items()}
            A[i] = new
        r += 1
        if r == m:
            break
    return r


# ---------------------------------------------------------------------------
# SNF entera exacta (via SNF euclidea sobre Z[phi]; factores enteros)
# ---------------------------------------------------------------------------
def _menor_primo(n):
    assert n > 1
    if n % 2 == 0:
        return 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return d
        d += 2
    return n


def _entero_de_factor_phi(f):
    """Convierte un factor de dense_snf (asociado a un entero positivo)."""
    N = abs(norm(f))
    n = isqrt(N)
    assert n * n == N, (f, N)
    assert n > 0
    u = div_exacto(f, (n, 0))
    assert is_unit(u), (f, n, u)
    return n


def snf_entera(filas, rank_q):
    """SNF sobre Z de una matriz entera dispersa, con cadena y etapas.

    Para una matriz de entradas enteras la SNF sobre Z[phi] tiene los
    mismos factores enteros salvo unidades (los primos partidos actuan
    con la misma valoracion en los dos primos conjugados).  Se extraen
    pivotes unidad +-1, luego se divide por el menor primo del contenido
    comun de las filas activas, y el bloque residual se resuelve con
    dense_snf sobre Z[phi].  No se presupone ningun conjunto de primos.
    """
    rows = []
    for row in filas:
        r = {}
        for c, (a, b) in row.items():
            assert b == 0, (c, a, b)
            if a:
                r[c] = a
        rows.append(r)
    active_rows = set(range(len(rows)))
    active_cols = set()
    for r in rows:
        active_cols.update(r.keys())
    C = 1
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
                    if abs(v) == 1:
                        clave = (lr, i, c)
                        if mejor is None or clave < mejor[0]:
                            mejor = (clave, i, c, v)
            if mejor is None:
                break
            _, pi, pc, pv = mejor
            row = rows[pi]
            if pv == -1:
                for c in list(row.keys()):
                    row[c] = -row[c]
            assert row[pc] == 1
            for i in active_rows:
                if i == pi:
                    continue
                r = rows[i]
                f = r.get(pc)
                if not f:
                    continue
                for c, val in row.items():
                    nv = r.get(c, 0) - f * val
                    if nv:
                        r[c] = nv
                    else:
                        r.pop(c, None)
                assert pc not in r
            active_rows.remove(pi)
            active_cols.discard(pc)
            rows[pi] = {}
            brutos.append(C)
            pivotes += 1
        if not any(rows[i] for i in active_rows):
            etapas.append((C, pivotes, "fin"))
            break
        g = 0
        for i in active_rows:
            for v in rows[i].values():
                g = gcd(g, abs(v))
        assert g > 0
        if g > 1:
            p = _menor_primo(g)
            for i in active_rows:
                r = rows[i]
                for c in list(r.keys()):
                    nv = r[c] // p
                    if nv:
                        r[c] = nv
                    else:
                        del r[c]
            etapas.append((C, pivotes, "divide %d" % p))
            C *= p
            continue
        ar = sorted(active_rows)
        ac = sorted(active_cols)
        mat = [[(rows[i].get(c, 0), 0) for c in ac] for i in ar]
        diag = dense_snf(mat)
        for d in diag:
            brutos.append(C * _entero_de_factor_phi(d))
        etapas.append((C, pivotes,
                       "denso %dx%d rango=%d" % (len(ar), len(ac), len(diag))))
        break
    assert len(brutos) == rank_q, (len(brutos), rank_q)
    assert all(n > 0 for n in brutos)
    for k in range(len(brutos) - 1):
        assert brutos[k + 1] % brutos[k] == 0, (k, brutos[k], brutos[k + 1])
    return brutos, etapas


def factorizar(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def fmt_cadena_entera(factores):
    partes = []
    i = 0
    while i < len(factores):
        j = i + 1
        while j < len(factores) and factores[j] == factores[i]:
            j += 1
        n = j - i
        f = str(factores[i])
        partes.append(f if n == 1 else "%s^%d" % (f, n))
        i = j
    return " | ".join(partes) if partes else "0"


def perfil_exponentes_primo(factores, p, K):
    vals = [0] * K
    for n in factores:
        a = 0
        m = n
        while m % p == 0:
            m //= p
            a += 1
        assert a < K, (n, p, a, K)
        vals[a] += 1
    return vals


# ---------------------------------------------------------------------------
# Perfiles modulares independientes sobre F_5 y F_5[pi]/(pi^2)
# ---------------------------------------------------------------------------
def rango_mod5_filas(filas, p=5, r=3):
    rows = []
    for row in filas:
        nr = {}
        for c, (a, b) in row.items():
            val = (a + b * r) % p
            if val:
                nr[c] = val
        if nr:
            rows.append(nr)
    return _eliminar_f5(rows, p)


def rango_mod5_dual_filas(filas, ncols, p=5, r=3):
    rows = []
    for row in filas:
        top = {}
        bot = {}
        for c, (a, b) in row.items():
            c0 = (a + r * b) % p
            c1 = b % p
            if c0:
                top[c] = c0
                bot[ncols + c] = c0
            if c1:
                bot[c] = (bot.get(c, 0) + c1) % p
        if top:
            rows.append(top)
        if bot:
            rows.append(bot)
    return _eliminar_f5(rows, p)


# ---------------------------------------------------------------------------
# Truncacion y analisis de un objeto
# ---------------------------------------------------------------------------
def truncar_objeto(V, adj, E, d):
    v = 0
    vecinos = sorted(adj[v])
    assert vecinos
    d2_vf = None
    for a in range(len(vecinos)):
        for b in range(a + 1, len(vecinos)):
            u, w = vecinos[a], vecinos[b]
            d2 = z_d2(V[u], V[w], d)
            if d2_vf is None or d2[0] < d2_vf[0]:
                d2_vf = d2
    assert d2_vf is not None
    W, newE, n_vf = truncar_d(V, adj, E, v, 1, 2, d2_vf, d)
    return W, newE, d2_vf, n_vf


def analizar(nombre, V, E, d, K=5):
    nv = len(V)
    filas = filas_rigidez_primitivas_d(V, E, d)
    rank_ent = rango_Q_entero(filas, nv, d)
    factores, etapas = snf_entera(filas, rank_ent)
    # factorizacion de cada factor invariante y soporte de primos
    soporte = set()
    for n in factores:
        fac = factorizar(n)
        prod = 1
        for p, e in fac.items():
            prod *= p ** e
        assert prod == n, (n, fac)
        soporte.update(fac.keys())
    # perfil 2-adico local independiente
    v2 = perfil_exponentes_primo(factores, 2, K)
    loc2 = perfil_local_2(filas, K=K)
    assert loc2 == v2, (nombre, loc2, v2)
    # perfil 5-adico racional; en Z[phi], 5 = unidad * pi^2
    v5 = perfil_exponentes_primo(factores, 5, K)
    vpi = [0] * (2 * K)
    for k, c in enumerate(v5):
        vpi[2 * k] += c
    c0 = rango_mod5_filas(filas)
    dual = rango_mod5_dual_filas(filas, d * nv)
    assert c0 == vpi[0], (nombre, c0, vpi[0])
    assert dual == 2 * c0, (nombre, dual, c0)
    assert rank_ent - c0 == sum(vpi[1:])
    return {
        "nombre": nombre, "V": nv, "E": len(E), "d": d,
        "rank": rank_ent, "libre": d * nv - rank_ent,
        "factores": factores, "soporte": soporte,
        "v2": v2, "v5": v5, "vpi": vpi,
        "loc2": loc2, "c0": c0, "dual": dual, "etapas": etapas,
    }


def tarea_0():
    print("\n[0] Geometria exacta y conteos V, E en Z^5 y Z^6")
    objetos = {}
    esperado = {
        (5, "simplex_coord"): (6, 15, 5, 25),
        (5, "cubo"): (32, 80, 5, 90),
        (5, "ortoplex"): (10, 40, 8, 64),
        (5, "demicubo"): (16, 80, 10, 110),
        (6, "simplex_coord"): (7, 21, 6, 36),
        (6, "cubo"): (64, 192, 6, 207),
        (6, "ortoplex"): (12, 60, 10, 100),
        (6, "demicubo"): (32, 240, 15, 300),
    }
    for d in (5, 6):
        for tipo in ("simplex_coord", "cubo", "ortoplex", "demicubo"):
            V, adj, E = construir_objeto(d, tipo)
            nv, ne = len(V), len(E)
            nombre = "%d-%s" % (d, tipo)
            assert all(len(a) == len(adj[0]) for a in adj), nombre
            longitudes = sorted(set(z_d2(V[i], V[j], d)
                                    for i, j in E))
            if tipo == "simplex_coord":
                assert len(longitudes) > 1, (nombre, longitudes)
            else:
                assert len(longitudes) == 1, (nombre, longitudes)
            W, E2, d2_vf, n_vf = truncar_objeto(V, adj, E, d)
            Vexp, Eexp, deg_exp, E2exp = esperado[(d, tipo)]
            assert (nv, ne) == (Vexp, Eexp), (nombre, nv, ne)
            assert len(adj[0]) == deg_exp, (nombre, len(adj[0]))
            assert len(E2) == E2exp, (nombre, len(E2))
            assert len(W) == nv - 1 + deg_exp, (nombre, len(W))
            assert len(set(E2)) == len(E2)
            print("  %-16s V=%3d E=%3d grado=%2d  trunc: V'=%3d E'=%3d"
                  "  d2_vf=%d vf_edges=%d arista^2=%s"
                  % (nombre, nv, ne, len(adj[0]), len(W), len(E2),
                     d2_vf[0], n_vf, longitudes))
            objetos[nombre] = (V, adj, E, W, E2, d, d2_vf, n_vf)
    return objetos


def control_snf_entera():
    """Pruebas de snf_entera con primos ajenos a {2, 5} (no forzado)."""
    print("\n[0b] Control de snf_entera con primos arbitrarios (matrices diag)")
    casos = [
        ([2], [2]),
        ([5], [5]),
        ([5, 5], [5, 5]),
        ([2, 3], [1, 6]),
        ([3, 6], [3, 6]),
        ([2, 11], [1, 22]),
        ([6, 10], [2, 30]),
        ([22, 33], [11, 66]),
        ([2, 3, 11], [1, 1, 66]),
    ]
    for vals, esp in casos:
        filas = [{i: (v, 0)} for i, v in enumerate(vals)]
        fac, _ = snf_entera(filas, len(vals))
        assert fac == esp, (vals, fac, esp)
        print("  diag%-14s -> SNF %s OK" % (str(vals), fmt_cadena_entera(fac)))
    print("  snf_entera detecta primos 3 y 11 sin suponer {2, 5}.")


def tarea_1(objetos):
    print("\n[1] Rigidez primitiva, truncacion t=1/2, rango exacto y SNF entera")
    control_snf_entera()
    resultados = {}
    for nombre in sorted(objetos):
        V, adj, E, W, E2, d, d2_vf, n_vf = objetos[nombre]
        rb = analizar(nombre + " base", V, E, d)
        rt = analizar(nombre + " trunc", W, E2, d)
        resultados[nombre + " base"] = rb
        resultados[nombre + " trunc"] = rt
        for r in (rb, rt):
            print("  %-24s V=%3d E=%3d rank_Q=%3d libre=%3d"
                  % (r["nombre"], r["V"], r["E"], r["rank"], r["libre"]))
            print("    SNF(Z): %s" % fmt_cadena_entera(r["factores"]))
            print("    primos=%s ; Z_2=%s ; Z_5=%s"
                  % (sorted(r["soporte"]), fmt_polinomio(r["v2"]),
                     fmt_polinomio(r["v5"])))
            print("    local_2=%s OK ; mod5=%d dual=%d OK"
                  % (r["loc2"], r["c0"], r["dual"]))
    return resultados


def _profundidad(vals):
    return max([k for k, c in enumerate(vals) if c and k > 0] or [0])


def tarea_2(objetos, resultados):
    print("\n[2] Lectura P2: soporte de primos por dimension y objeto")
    regulares = [n for n in sorted(objetos)
                 if "simplex_coord" not in n]
    todos = sorted(objetos)
    sop_regular = set()
    sop_todo = set()
    for n in todos:
        for suf in (" base", " trunc"):
            s = resultados[n + suf]["soporte"]
            sop_todo |= s
            if n in regulares:
                sop_regular |= s
    print("  objetos regulares (cubo, ortoplex, demicubo; 5D y 6D):")
    print("    soporte de primos = %s" % sorted(sop_regular))
    print("  incluyendo simplices coordenados (NO regulares):")
    print("    soporte de primos = %s" % sorted(sop_todo))
    impares_reg = sorted(p for p in sop_regular if p != 2)
    impares_todo = sorted(p for p in sop_todo if p != 2)
    print("  primos impares (regulares) = %s" % impares_reg)
    print("  primos impares (todos)      = %s" % impares_todo)
    if impares_reg:
        print("  HALLAZGO/REFUTACION: aparece primo impar %s en objeto"
              " regular 5D/6D; refuta la extrapolacion 2-primaria." % impares_reg)
    else:
        print("  Respuesta P2: en los 8 objetos (16 matrices) la torsion es"
              " 2-primaria; no aparece ningun primo impar.")
    if impares_todo:
        print("  HALLAZGO adicional en control NO regular (simplex"
              " coordenado): primos %s" % impares_todo)
    print("  En particular no hay torsion 5-adica (Z_5 = rank en cada objeto),")
    print("  asi que tampoco hay torsion pi = phi - 3 en este control Z.")

    print("\n  Profundidad 2-adica maxima base -> trunc (H3):")
    for n in todos:
        b = resultados[n + " base"]
        t = resultados[n + " trunc"]
        assert _profundidad(b["v2"]) == _profundidad(t["v2"]), n
        assert _profundidad(b["v5"]) == 0 == _profundidad(t["v5"]), n
        print("    %-16s prof_2: %d -> %d (conservada) ; prof_5: 0 -> 0 ;"
              " rank %d -> %d"
              % (n, _profundidad(b["v2"]), _profundidad(t["v2"]),
                 b["rank"], t["rank"]))
    print("  H3 continua en estos 8 objetos: profundidad 2-adica maxima"
          " conservada y torsion solo 2-primaria.")
    print("  Los simplices coordenados (no regulares) tampoco aportan"
          " primos impares.")


def tarea_3(objetos, resultados):
    print("\n[3] H2: invarianza primitiva del corte racional t")
    cortes = [(1, 2), (1, 3), (2, 5), (3, 7)]
    for nombre in sorted(objetos):
        V, adj, E, W0, E2_0, d, d2_vf, n_vf = objetos[nombre]
        ref = None
        for num, den in cortes:
            W, E2, _ = truncar_d(V, adj, E, 0, num, den, d2_vf, d)
            assert E2 == E2_0
            filas = filas_rigidez_primitivas_d(W, E2, d)
            if ref is None:
                ref = filas
                ref12 = filas_rigidez_primitivas_d(W0, E2_0, d)
                assert _filas_iguales(filas, ref12), nombre
            else:
                assert _filas_iguales(filas, ref), (nombre, num, den)
        print("  %-16s filas primitivas identicas en t = 1/2, 1/3, 2/5, 3/7"
              % nombre)
    print("  H2 confirmada en los 8 objetos: la fila primitiva depende solo"
          " de la direccion de arista, no de t.")


def _filas_iguales(fa, fb):
    if len(fa) != len(fb):
        return False
    for ra, rb in zip(fa, fb):
        if ra != rb:
            return False
    return True


def tarea_4(resultados):
    print("\n[4] Cierre numerico exacto (regresion sellada)")
    esperado = {
        "5-cubo base": (80, "1^80", (80, 0, 0, 0, 0)),
        "5-cubo trunc": (90, "1^90", (90, 0, 0, 0, 0)),
        "5-demicubo base": (65, "1^49 | 2^16", (49, 16, 0, 0, 0)),
        "5-demicubo trunc": (100, "1^75 | 2^25", (75, 25, 0, 0, 0)),
        "5-ortoplex base": (35, "1^30 | 2^4 | 4", (30, 4, 1, 0, 0)),
        "5-ortoplex trunc": (60, "1^52 | 2^6 | 4^2", (52, 6, 2, 0, 0)),
        "5-simplex_coord base": (15, "1^15", (15, 0, 0, 0, 0)),
        "5-simplex_coord trunc": (25, "1^25", (25, 0, 0, 0, 0)),
        "6-cubo base": (192, "1^192", (192, 0, 0, 0, 0)),
        "6-cubo trunc": (207, "1^207", (207, 0, 0, 0, 0)),
        "6-demicubo base": (171, "1^129 | 2^42", (129, 42, 0, 0, 0)),
        "6-demicubo trunc": (240, "1^179 | 2^61", (179, 61, 0, 0, 0)),
        "6-ortoplex base": (51, "1^45 | 2^5 | 4", (45, 5, 1, 0, 0)),
        "6-ortoplex trunc": (90, "1^80 | 2^8 | 4^2", (80, 8, 2, 0, 0)),
        "6-simplex_coord base": (21, "1^21", (21, 0, 0, 0, 0)),
        "6-simplex_coord trunc": (36, "1^36", (36, 0, 0, 0, 0)),
    }
    for nombre in sorted(esperado):
        r = resultados[nombre]
        rk, cad, v2e = esperado[nombre]
        assert r["rank"] == rk, (nombre, r["rank"], rk)
        assert fmt_cadena_entera(r["factores"]) == cad, nombre
        assert tuple(r["v2"]) == v2e, (nombre, r["v2"], v2e)
        assert r["soporte"] <= {2}, (nombre, r["soporte"])
        assert sum(r["v5"]) == r["rank"] and r["v5"][0] == r["rank"]
    print("  16 cadenas SNF, rangos y perfiles Z_2 coinciden con lo impreso;"
          " soporte {2} o vacio.")
    print("  Ningun factor divisible por 5: Z_5 = rank en las 16 matrices.")


def main():
    print("perfil_truncacion_5d6d_racional.py — P2: politopos racionales 5D/6D")
    print("=" * 74)
    objetos = tarea_0()
    res = tarea_1(objetos)
    tarea_2(objetos, res)
    tarea_3(objetos, res)
    tarea_4(res)
    print("\nTODO OK: perfil_truncacion_5d6d_racional.py")


if __name__ == "__main__":
    main()

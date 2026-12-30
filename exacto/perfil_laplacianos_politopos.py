#!/usr/bin/env python3
"""
perfil_laplacianos_politopos.py — P6: complejos de celdas de 4-politopos,
homologia topologica y Laplacianos de Hodge combinatorios.

Python puro (int/Fraction), cero floats, cero red, cero reloj.
Verificacion ejecutable del preregistro P6 de NOTA_PROYECCION_DIMENSIONES.md.

Traduccion:
  Para un complejo de celdas de dimension 4 con grupos de cadenas
  C_k (dims n_k), matrices de borde enteras d_k : C_k -> C_{k-1}
  (dims n_{k-1} x n_k) y d_{k-1} d_k = 0:
    - La homologia topologica H_k = ker d_k / im d_{k+1} se lee en
      los numeros de Betti (sobre Q) y en la SNF de d_{k+1}
      (factores > 1 = torsion de H_k).
    - El Laplaciano de Hodge combinatorio en C_k es
        L_k = d_k^T d_k + d_{k+1} d_{k+1}^T   (n_k x n_k).
      Si hay kernel 1D (H_k = Z), se reduce por un cofactor (se
      elimina fila y columna 0) y se verifica que el cofactor es de
      rango pleno.  La SNF de L_k (o de su reducido) da el grupo
      critico/grupo de torsion combinatoria coker(L_k).
    - Para cada primo p del soporte se comprueba el perfil Z_p:
        Z_p(0) = rank_Fp, Z_p(1) = rank_Q,
        Z_p'(1) = sum_i v_p(s_i), Delta_p = sum_{v>=2}(v-1).

Secciones:
  [0] Construccion de los bordes de 5-, 16-, 8- (dual) y 24-celda;
      verificacion d_{k-1} d_k = 0 y dimensiones (n_0,...,n_4);
      esqueleto de 600-celda (120 vertices, 720 aristas, 12-regular).
  [1] Homologia topologica: SNF de los bordes d_k y numeros de Betti.
      Los cuatro 4-politopos regulares tienen borde 3-esferico:
      H_0 = Z, H_3 = Z, H_1 = H_2 = 0, SNF(d_k) = 1^r (sin torsion).
  [2] Laplacianos de Hodge L_0..L_3 reducidos en L_0 y L_3 (kernel 1D)
      de 5-, 16-, 8- y 24-celda; L_0 reducido de 600-celda.  Se
      publica la SNF exacta, el soporte de primos y los perfiles Z_p.
  [3] Controles:
        - RP^2: torsion conocida H_1 = Z/2 (SNF d2 = 1^9 | 2) y
          laplacianos con primos {2, 3}.
        - Moore M(Z/3, 1): d2 = [3], H_1 = Z/3 (profundidad 1),
          L_1 = L_2 = [9] (profundidad 2, Delta_3 = 1).
        - Camino P3 (arbol): L_red con SNF 1^2, sin torsion.
  [4] Contraste: la torsion de homologia de los bordes esfericos es
      nula; la de los Laplacianos combinatorios no; sus primos
      racionales {2,3,5,7} incluyen impares ajenos a la torsion de
      rigidez `(2)` y `(pi)` del par aureo (el complejo de celdas
      vive sobre Z, no sobre Z[phi]).
  [5] Cierre de regresion exacta (cadenas SNF y soportes sellados).
"""

from collections import Counter
from itertools import combinations, product

from exacto.perfil_truncacion_4d import vertices_24, vertices_600, z_d2
from exacto.perfil_raices_realizabilidad import snf_diag, perfil_de_matriz
from exacto.perfil_homologia_torsion import (
    complejo_simplicial, mat_mul, homologia, verificar_superficie,
    comprobar_perfil, perfil_por_snf, vp,
)
from exacto.perfil_truncacion_5d6d_racional import factorizar
from exacto.perfil_smith_anillo import deriv1, delta_perfil, Z0, Z1
from exacto.familia_mdp import _rango_Q, _rango_Fp


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def transp(M):
    return [list(r) for r in zip(*M)]


def lap_hodge(dlo, dhi, size):
    """L_k = d_k^T d_k + d_{k+1} d_{k+1}^T en C_k (dimension size)."""
    L = [[0] * size for _ in range(size)]
    if dlo is not None:
        A = mat_mul(transp(dlo), dlo)
        for i in range(size):
            for j in range(size):
                L[i][j] += A[i][j]
    if dhi is not None:
        A = mat_mul(dhi, transp(dhi))
        for i in range(size):
            for j in range(size):
                L[i][j] += A[i][j]
    return L


def reducir_cofactor(M):
    """Elimina fila 0 y columna 0."""
    n = len(M)
    return [[M[i][j] for j in range(1, n)] for i in range(1, n)]


def cadena(factores):
    """Cadena SNF en el formato '1^10 | 2^2 | ...'."""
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


def soporte_y_valuaciones(factores):
    """Devuelve (primos ordenados, dict p -> suma de v_p)."""
    vp_tot = {}
    for x in factores:
        assert x > 0
        for p, e in factorizar(x).items():
            vp_tot[p] = vp_tot.get(p, 0) + e
    return sorted(vp_tot), dict(sorted(vp_tot.items()))


def verificar_perfil_rapido(M, p, snf, rq):
    """Comprueba Z_p(0), Z_p(1), Z_p'(1) y Delta_p a partir de una SNF
    ya calculada (evita repetir snf_diag en matrices grandes)."""
    prof = perfil_por_snf(snf, p)
    assert Z1(prof) == rq, (p, prof, rq)
    assert Z0(prof) == _rango_Fp(M, p), (p, prof)
    s = 0
    for x in snf:
        s += vp(x, p)
    assert deriv1(prof) == s, (p, prof, s)
    rhs = sum(vp(x, p) - 1 for x in snf if x % p == 0)
    assert delta_perfil(prof) == rhs, (p, delta_perfil(prof), rhs)
    return prof


# ---------------------------------------------------------------------------
# Construccion de complejos de celdas
# ---------------------------------------------------------------------------
def complejo_desde_facetas(facetas, dim_max):
    """Complejo simplicial puro dado por facetas (cada una de dim dim_max).
    Devuelve (matrices de borde d_1..d_{dim_max}, dims por grado)."""
    caras = set()
    for f in facetas:
        f = tuple(sorted(f))
        for k in range(1, len(f) + 1):
            for sub in combinations(f, k):
                caras.add(sub)
    por_dim = {}
    for f in caras:
        por_dim.setdefault(len(f) - 1, []).append(f)
    for k in por_dim:
        por_dim[k].sort()
    tam = [len(por_dim.get(k, [])) for k in range(dim_max + 1)]
    idx = [{f: i for i, f in enumerate(por_dim.get(k, []))}
           for k in range(dim_max + 1)]
    bordes = []
    for k in range(1, dim_max + 1):
        A = por_dim.get(k - 1, [])
        B = por_dim.get(k, [])
        M = [[0] * len(B) for _ in range(len(A))]
        for j, s in enumerate(B):
            for i in range(len(s)):
                cara = s[:i] + s[i + 1:]
                M[idx[k - 1][cara]][j] += (-1) ** i
        bordes.append(M)
    return bordes, tam


def construir_5_celda():
    """Borde del 4-simplex (5-celda): facetas = omitir un vertice."""
    facetas = [tuple(x for x in range(5) if x != i) for i in range(5)]
    return complejo_desde_facetas(facetas, 3)


def construir_16_celda():
    """Borde del ortoplex 4D (16-celda): 8 vertices en 4 pares opuestos,
    16 facetas que eligen un signo por par."""
    facetas = []
    for signs in product((0, 1), repeat=4):
        facetas.append(tuple(sorted(2 * i + signs[i] for i in range(4))))
    return complejo_desde_facetas(facetas, 3)


def construir_8_celda(ds16):
    """Borde del hipercubo 4D (8-celda) como complejo dual de 16-celda:
    d_k(dual) = d_{4-k}(primal)^T y dims invertidas."""
    ds, dims = ds16
    return [transp(ds[2]), transp(ds[1]), transp(ds[0])], dims[::-1]


def construir_24_celda():
    """Borde de la 24-celda: 24 vertices (vertices_24), aristas a d^2=4,
    triangulos = cliques de tamano 3, celdas = octaedros inducidos de 6
    vertices con grado interno 4.  d3 se orienta propagando signos por
    aristas compartidas y se verifica d2*d3 = 0."""
    V = vertices_24()
    n = len(V)
    E = [(i, j) for i in range(n) for j in range(i + 1, n)
         if sum((V[i][k] - V[j][k]) ** 2 for k in range(4)) == 4]
    Ei = {e: i for i, e in enumerate(E)}
    adj = [set() for _ in V]
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    tris = [t for t in combinations(range(n), 3)
            if t[1] in adj[t[0]] and t[2] in adj[t[0]] and t[2] in adj[t[1]]]
    ti = {t: i for i, t in enumerate(tris)}
    d1 = [[0] * len(E) for _ in range(n)]
    for j, (u, v) in enumerate(E):
        d1[v][j] += 1
        d1[u][j] -= 1
    d2 = [[0] * len(tris) for _ in range(len(E))]
    for j, (a, b, c) in enumerate(tris):
        for (u, v), s in (((b, c), 1), ((a, c), -1), ((a, b), 1)):
            d2[Ei[(min(u, v), max(u, v))]][j] += s
    celdas = [sub for sub in combinations(range(n), 6)
              if all(len(adj[i] & set(sub)) == 4 for i in sub)]
    d3 = [[0] * len(celdas) for _ in range(len(tris))]
    incidencias = Counter()
    for ci, cel in enumerate(celdas):
        cfaces = [ti[t] for t in combinations(cel, 3) if t in ti]
        assert len(cfaces) == 8, (ci, len(cfaces))
        ef = {}
        for f in cfaces:
            a, b, c = tris[f]
            for e in ((min(a, b), max(a, b)),
                      (min(a, c), max(a, c)),
                      (min(b, c), max(b, c))):
                ef.setdefault(e, []).append(f)
        coeff = {cfaces[0]: 1}
        pila = [cfaces[0]]
        while pila:
            f = pila.pop()
            cf = coeff[f]
            a, b, c = tris[f]
            for e in ((min(a, b), max(a, b)),
                      (min(a, c), max(a, c)),
                      (min(b, c), max(b, c))):
                ei = Ei[e]
                sf = d2[ei][f]
                for g in ef[e]:
                    if g == f:
                        continue
                    cg = -cf * sf * d2[ei][g]
                    if g in coeff:
                        assert coeff[g] == cg
                    else:
                        coeff[g] = cg
                        pila.append(g)
        assert len(coeff) == 8
        for f, s in coeff.items():
            d3[f][ci] = s
            incidencias[f] += 1
    assert len(celdas) == 24 and len(tris) == 96 and len(E) == 96
    assert incidencias[0] == 2 and set(incidencias.values()) == {2}
    return [d1, d2, d3], [n, len(E), len(tris), len(celdas)]


def construir_esqueleto_600():
    """Esqueleto 1D de la 600-celda en Z[phi]: aristas con z_d2 = 4
    (120 vertices, 720 aristas, grado 12).  Devuelve d1 (120 x 720)."""
    V = vertices_600()
    n = len(V)
    E = [(i, j) for i in range(n) for j in range(i + 1, n)
         if z_d2(V[i], V[j]) == (4, 0)]
    d1 = [[0] * len(E) for _ in range(n)]
    for j, (u, v) in enumerate(E):
        d1[v][j] += 1
        d1[u][j] -= 1
    grados = [0] * n
    for u, v in E:
        grados[u] += 1
        grados[v] += 1
    assert n == 120 and len(E) == 720 and set(grados) == {12}
    return d1, n


# ---------------------------------------------------------------------------
# Verificacion de borde y homologia
# ---------------------------------------------------------------------------
def verificar_borde(ds, dims, nombre):
    """Comprueba shapes, d_{k-1} d_k = 0, rangos, Betti de esfera S^3 y
    SNF de bordes todo 1 (sin torsion de homologia)."""
    assert len(ds) == len(dims) - 1
    for k, d in enumerate(ds, start=1):
        assert len(d) == dims[k - 1], (nombre, k, len(d))
        assert len(d[0]) == dims[k], (nombre, k, len(d[0]))
    for k in range(1, len(ds)):
        prod = mat_mul(ds[k - 1], ds[k])
        assert all(x == 0 for row in prod for x in row), (nombre, k)
    rangos = [_rango_Q(d) for d in ds]
    # d_k : C_k -> C_{k-1}, k = 1..4; rank(d_k) = r_{k-1}? usar lista:
    # rank_d[k] = rank de d_k (1..4).  Aqui ds[0]=d1, ..., ds[3]=d4.
    r = [None] + rangos
    betti = []
    for k in range(len(dims)):
        n_k = dims[k]
        rk_in = r[k] if k >= 1 else 0
        rk_out = r[k + 1] if k + 1 < len(r) else 0
        betti.append(n_k - rk_in - rk_out)
    assert betti == [1, 0, 0, 1], (nombre, betti, rangos)
    snfs = [snf_diag(d) for d in ds]
    for k, s in enumerate(snfs, start=1):
        assert all(x == 1 for x in s), (nombre, k, s)
        assert len(s) == rangos[k - 1], (nombre, k, len(s), rangos[k - 1])
    return rangos, betti


def analizar_laplacianos(nombre, ds, dims):
    """Calcula L_k (reducidos en k=0,3 si H_k=Z), su SNF exacta, soporte
    de primos y perfiles Z_p; verifica kernel 1D y cofactor de rango pleno."""
    res = {}
    dim_max = len(ds)
    for k in range(dim_max + 1):
        dlo = ds[k - 1] if k >= 1 else None
        dhi = ds[k] if k <= dim_max - 1 else None
        size = dims[k]
        L = lap_hodge(dlo, dhi, size)
        rq = _rango_Q(L)
        if k in (0, dim_max):
            assert rq == size - 1, (nombre, k, rq, size)
            M = reducir_cofactor(L)
            assert _rango_Q(M) == size - 1, (nombre, k, "cofactor")
            etiqueta = "L%d_red" % k
        else:
            assert rq == size, (nombre, k, rq, size)
            M = L
            etiqueta = "L%d" % k
        snf = snf_diag(M)
        assert len(snf) == len(M), (nombre, k, len(snf), len(M))
        for x in snf:
            assert x > 0
        primos, vp_tot = soporte_y_valuaciones(snf)
        # Identidades del perfil Z_p para todo primo del soporte y para
        # los primos de control 2,3,5,7 (donde el perfil debe ser (rank,)).
        for p in sorted(set(primos) | {2, 3, 5, 7}):
            prof = verificar_perfil_rapido(M, p, snf, len(M))
            if len(M) <= 32:
                # contraste con el ayudante sellado en matrices pequenas
                assert perfil_de_matriz(M, p) == prof, (nombre, k, p)
            if p not in primos:
                assert Z0(prof) == len(M) == Z1(prof), (nombre, k, p, prof)
                assert deriv1(prof) == 0 and delta_perfil(prof) == 0
        res[k] = {
            "etiqueta": etiqueta,
            "dim": len(M),
            "snf": snf,
            "cadena": cadena(snf),
            "primos": primos,
            "vp": vp_tot,
        }
    return res


# ---------------------------------------------------------------------------
# [0]-[1] Construccion y homologia de los cuatro 4-politopos
# ---------------------------------------------------------------------------
def tarea_0_1():
    print("[0] Construccion de bordes de 5-, 16-, 8- y 24-celda")
    complejos = {}
    d5, dims5 = construir_5_celda()
    d16, dims16 = construir_16_celda()
    d8, dims8 = construir_8_celda((d16, dims16))
    d24, dims24 = construir_24_celda()
    complejos["5-celda"] = (d5, dims5, [5, 10, 10, 5])
    complejos["16-celda"] = (d16, dims16, [8, 24, 32, 16])
    complejos["8-celda"] = (d8, dims8, [16, 32, 24, 8])
    complejos["24-celda"] = (d24, dims24, [24, 96, 96, 24])

    for nombre in ("5-celda", "16-celda", "8-celda", "24-celda"):
        ds, dims, grados = complejos[nombre]
        print("\n  %s: dims (n0..n3) = %s" % (nombre, dims))
        assert dims == grados, (nombre, dims, grados)
        for k, d in enumerate(ds, start=1):
            assert len(d) == dims[k - 1] and len(d[0]) == dims[k]
            u = set(x for row in d for x in row)
            assert u <= {-1, 0, 1}, (nombre, k, u)
            print("    d%d: %dx%d" % (k, len(d), len(d[0])))

    print("\n[1] Homologia topologica de los bordes (esferas S^3)")
    for nombre in ("5-celda", "16-celda", "8-celda", "24-celda"):
        ds, dims, _ = complejos[nombre]
        rangos, betti = verificar_borde(ds, dims, nombre)
        print("  %-9s rank_Q(d1..d3)=%s ; Betti=%s ; SNF(d_k)=1^r"
              % (nombre, rangos, betti))
        print("            H_0=Z, H_1=0, H_2=0, H_3=Z ; torsion de"
              " homologia = 0")
    return complejos


# ---------------------------------------------------------------------------
# [2] Laplacianos de Hodge de los cuatro 4-politopos y 600-celda
# ---------------------------------------------------------------------------
def tarea_2(complejos):
    print("\n[2] Laplacianos de Hodge L_k (reducidos en k=0,3)")
    resultados = {}
    for nombre in ("5-celda", "16-celda", "8-celda", "24-celda"):
        ds, dims, _ = complejos[nombre]
        res = analizar_laplacianos(nombre, ds, dims)
        resultados[nombre] = res
        print("\n  %s:" % nombre)
        for k in range(4):
            r = res[k]
            print("    %-7s dim=%d rank=%d primos=%s vp=%s"
                  % (r["etiqueta"], r["dim"], r["dim"], r["primos"], r["vp"]))
            print("      SNF: %s" % r["cadena"])

    print("\n  600-celda (solo L_0 reducido, 119x119; esqueleto 1D):")
    d1_600, n600 = construir_esqueleto_600()
    L600 = lap_hodge(None, d1_600, n600)
    assert _rango_Q(L600) == n600 - 1
    M600 = reducir_cofactor(L600)
    assert len(M600) == 119 and _rango_Q(M600) == 119
    snf600 = snf_diag(M600)
    assert len(snf600) == 119
    primos600, vp600 = soporte_y_valuaciones(snf600)
    for p in sorted(set(primos600) | {2, 3, 5, 7}):
        prof = verificar_perfil_rapido(M600, p, snf600, 119)
        if p not in primos600:
            assert Z0(prof) == 119 == Z1(prof), (p, prof)
            assert deriv1(prof) == 0 and delta_perfil(prof) == 0
    res600 = {"etiqueta": "L0_red", "dim": 119, "snf": snf600,
              "cadena": cadena(snf600), "primos": primos600, "vp": vp600}
    resultados["600-celda"] = {0: res600}
    print("    L0_red  dim=119 rank=119 primos=%s vp=%s"
          % (primos600, vp600))
    print("      SNF: %s" % res600["cadena"])
    return resultados


# ---------------------------------------------------------------------------
# [3] Controles: RP^2, Moore M(Z/3,1) y camino P3
# ---------------------------------------------------------------------------
def tarea_3():
    print("\n[3] Controles de torsion conocida y laplaciano sin torsion")

    # --- RP^2: H_1 = Z/2, laplacianos con primos {2, 3} ---
    rp2 = [(0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 5), (0, 4, 5),
           (1, 2, 5), (1, 3, 4), (1, 4, 5), (2, 3, 4), (2, 3, 5)]
    verts, edges, faces, d1, d2 = complejo_simplicial(rp2)
    V, E, F = verificar_superficie(verts, edges, faces)
    assert (V, E, F) == (6, 15, 10)
    b0, b1, b2, snf_d2, tors = homologia(d1, d2)
    assert (b0, b1, b2) == (1, 0, 0)
    assert snf_d2 == [1] * 9 + [2], snf_d2
    assert tors == [2], tors
    print("\n  RP^2: (V,E,F)=(6,15,10); Betti_Q=(1,0,0);"
          " SNF(d2)=1^9 | 2 -> H_1 torsion = Z/2")
    ds_rp = [d1, d2]
    dims_rp = [V, E, F]
    res_rp = {}
    for k in range(3):
        dlo = ds_rp[k - 1] if k >= 1 else None
        dhi = ds_rp[k] if k <= 1 else None
        L = lap_hodge(dlo, dhi, dims_rp[k])
        M = reducir_cofactor(L) if k == 0 else L
        snf = snf_diag(M)
        assert len(snf) == len(M)
        prims, vp_tot = soporte_y_valuaciones(snf)
        for p in sorted(set(prims) | {2, 3, 5, 7}):
            comprobar_perfil(M, p, perfil_de_matriz(M, p), snf)
        res_rp[k] = snf
        print("    L%d%s dim=%d primos=%s SNF=%s"
              % (k, "_red" if k == 0 else "", len(M), prims, cadena(snf)))
    assert cadena(res_rp[0]) == "1 | 6^4"
    assert cadena(res_rp[1]) == "1^8 | 2^2 | 6 | 36^4"
    assert cadena(res_rp[2]) == "1^5 | 2 | 6^3 | 12"
    assert set(soporte_y_valuaciones(res_rp[0])[0]) == {2, 3}
    print("    Contraste: H_1 solo tiene torsion 2, pero los Laplacianos")
    print("    ya tienen primos {2, 3}; la torsion del laplaciano es")
    print("    un invariante combinatorio distinto del de homologia.")

    # --- Moore M(Z/3,1): H_1 = Z/3; L_1 = L_2 = [9] (profundidad 2) ---
    d1m = [[0]]
    d2m = [[3]]
    h = mat_mul(d1m, d2m)
    assert h == [[0]]
    snf_m = snf_diag(d2m)
    assert snf_m == [3]
    prof_m = perfil_de_matriz(d2m, 3)
    assert prof_m == (0, 1) and deriv1(prof_m) == 1 and delta_perfil(prof_m) == 0
    Lm1 = lap_hodge(d1m, d2m, 1)
    Lm2 = lap_hodge(d2m, None, 1)
    assert Lm1 == [[9]] and Lm2 == [[9]]
    for M in (Lm1, Lm2):
        s = snf_diag(M)
        assert s == [9]
        pr = perfil_de_matriz(M, 3)
        comprobar_perfil(M, 3, pr, s)
        assert pr == (0, 0, 1) and deriv1(pr) == 2 and delta_perfil(pr) == 1
    print("\n  Moore M(Z/3,1): d2=[3] -> H_1=Z/3 (SNF=[3], Z_3=(0,1),"
          " Delta_3=0)")
    print("    L_1=L_2=[9] -> SNF=[9], Z_3=(0,0,1), Z_3'(1)=2, Delta_3=1")
    print("    Mismo primo 3 con profundidades distintas: homologia 1,"
          " laplaciano 2.")

    # --- Camino P3: arbol -> grupo critico trivial (sin torsion) ---
    Lp = [[1, -1], [-1, 2]]
    snfp = snf_diag(Lp)
    assert snfp == [1, 1], snfp
    primsp, vpp = soporte_y_valuaciones(snfp)
    assert primsp == [] and vpp == {}
    for p in (2, 3, 5, 7):
        prof = perfil_de_matriz(Lp, p)
        comprobar_perfil(Lp, p, prof, snfp)
        assert prof == (2,)
    print("\n  Camino P3 (arbol): L_red=[[1,-1],[-1,2]], SNF=1^2,")
    print("    soporte de primos vacio -> laplaciano sin torsion (control).")
    return {"rp2": res_rp, "moore": snf_m, "path": snfp}


# ---------------------------------------------------------------------------
# [4] Contraste con homologia y con rigidez
# ---------------------------------------------------------------------------
def tarea_4(resultados):
    print("\n[4] Contraste homologia / laplaciano / rigidez")
    union_lap = set()
    for nombre in ("5-celda", "16-celda", "8-celda", "24-celda",
                   "600-celda"):
        for k, r in resultados[nombre].items():
            union_lap |= set(r["primos"])
    assert union_lap == {2, 3, 5, 7}, union_lap
    print("  Homologia de los cuatro bordes (5,16,8,24): sin torsion")
    print("    (SNF de d_k = 1^r, Betti (1,0,0,1)).")
    print("  Torsion de Laplacianos combinatorios (Z):")
    for nombre in ("5-celda", "16-celda", "8-celda", "24-celda",
                   "600-celda"):
        ps = sorted({p for r in resultados[nombre].values()
                     for p in r["primos"]})
        print("    %-9s primos=%s" % (nombre, ps))
    print("  Union de primos de Laplacianos = %s" % sorted(union_lap))
    print("  La torsion de los bordes esfericos es nula; los primos")
    print("  racionales {3, 5, 7} de algunos Laplacianos no aparecen en")
    print("  la rigidez del par aureo (solo (2) y (pi)), y el complejo")
    print("  de celdas vive sobre Z, no sobre Z[phi]: no se identifica")
    print("  una clase de laplaciano con una clase de rigidez.")


# ---------------------------------------------------------------------------
# [5] Regresion exacta sellada
# ---------------------------------------------------------------------------
def tarea_5(resultados):
    print("\n[5] Regresion exacta (cadenas SNF y soportes sellados)")
    esperado = {
        "5-celda": {
            0: ("1 | 5^3", [5]),
            1: ("5^10", [5]),
            2: ("5^10", [5]),
            3: ("1 | 5^3", [5]),
        },
        "16-celda": {
            0: ("1^3 | 3 | 12 | 48^2", [2, 3]),
            1: ("1^12 | 12^6 | 96^6", [2, 3]),
            2: ("1^16 | 2^4 | 24^8 | 192^4", [2, 3]),
            3: ("1^8 | 2^2 | 8 | 24^3 | 96", [2, 3]),
        },
        "8-celda": {
            0: ("1^8 | 2^2 | 8 | 24^3 | 96", [2, 3]),
            1: ("1^16 | 2^4 | 24^8 | 192^4", [2, 3]),
            2: ("1^12 | 12^6 | 96^6", [2, 3]),
            3: ("1^3 | 3 | 12 | 48^2", [2, 3]),
        },
        "24-celda": {
            0: ("1^10 | 2^2 | 4^3 | 80^6 | 320 | 960", [2, 3, 5]),
            1: ("1^66 | 2^2 | 4^8 | 8^4 | 40 | 80^2 | 160^4 | 320"
                " | 6400^6 | 76800 | 691200", [2, 3, 5]),
            2: ("1^66 | 2^2 | 4^8 | 8^4 | 40 | 80^2 | 160^4 | 320"
                " | 6400^6 | 76800 | 691200", [2, 3, 5]),
            3: ("1^10 | 2^2 | 4^3 | 80^6 | 320 | 960", [2, 3, 5]),
        },
        "600-celda": {
            0: ("1^76 | 2^3 | 6^4 | 42 | 84^3 | 252^7 | 504^9 | 1008"
                " | 5040^6 | 25200 | 151200^8", [2, 3, 5, 7]),
        },
    }
    for nombre in esperado:
        for k, (cad, prims) in esperado[nombre].items():
            r = resultados[nombre][k]
            assert r["cadena"] == cad, (nombre, k, r["cadena"])
            assert r["primos"] == prims, (nombre, k, r["primos"])
    print("  Cadenas SNF y soportes de 5, 16, 8, 24 (L0..L3) y 600 (L0_red)")
    print("  coinciden exactamente con lo impreso; simetria dual 8<->16")
    print("  (L0<->L3, L1<->L2) y L1=L2 en 24-celda verificadas.")


def main():
    print("perfil_laplacianos_politopos.py — P6: homologia y Laplacianos")
    print("de Hodge de 4-politopos regulares")
    print("=" * 76)
    complejos = tarea_0_1()
    resultados = tarea_2(complejos)
    tarea_3()
    tarea_4(resultados)
    tarea_5(resultados)
    print("\nTODO OK: perfil_laplacianos_politopos.py")


if __name__ == "__main__":
    main()

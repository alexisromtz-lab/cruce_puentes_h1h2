#!/usr/bin/env python3
"""
perfil_truncacion_h3_phi.py — P1: escalera H3 en Z[phi] (icosaedro y
dodecaedro regulares), SNF global y perfiles locales Z_2, Z_pi, base y
truncacion de un vertice en t = 1/2.

Python puro (int/Fraction), cero floats, cero red, cero reloj, stdlib.

Objeto:
  - icosaedro: 12 vertices en Z[phi]^3, 30 aristas de longitud 2
    (distancia al cuadrado 4 = (4,0));
  - dodecaedro dual: 20 vertices en Z[phi]^3, 30 aristas de longitud
    2/phi (distancia al cuadrado 8 - 4*phi = (8,-4)); vecinos a distancia
    al cuadrado 4 = (4,0) en la figura de vertice.
  - matriz de rigidez 3D con filas primitivas (direccion de arista
    dividida por el gcd de sus componentes enteras en la base {1, phi});
  - truncacion de un vertice v en t = 1/2: se elimina v, se anaden los
    puntos de corte en sus aristas incidentes y las aristas de la figura
    de vertice (distancia al cuadrado 4); el resto de aristas se conserva.

Pregunta preregistrada (NOTA_PROYECCION_DIMENSIONES.md P1):
  ¿la torsion en pi = phi - 3 (primo ramificado sobre 5) ya aparece en
  H3 (icosaedro/dodecaedro) o solo en H4 (600/120)?

No se fuerza el resultado: el script verifica construccion, rango exacto
sobre Q(phi) (realificacion 2m x 2n con Fraction), SNF global sobre
Z[phi] (descomposicion unidad * 2^a * pi^b; cualquier otro primo haria
fallar el assert de descomposicion) y coherencia con Z_2 y Z_pi. El
resultado se imprime y se registra en la nota con dos corridas
byte-identicas.
"""

from fractions import Fraction
from itertools import product

from exacto.perfil_truncacion_4d_snf_global import (
    ZERO,
    PHI,
    add,
    sub,
    mul,
    fmt_cadena,
    fmt_polinomio,
    snf_global,
)
from exacto.perfil_truncacion_4d_smith_phi import perfil_local_2
from exacto.perfil_truncacion_4d_clase5 import _eliminar_f5


INV_PHI = (-1, 1)  # 1/phi = phi - 1


# ---------------------------------------------------------------------------
# Geometria exacta de H3 en Z[phi]^3
# ---------------------------------------------------------------------------
def _perm_ciclicas(x, y, z):
    return [(x, y, z), (y, z, x), (z, x, y)]


def vertices_icosaedro():
    V = set()
    for s1 in (1, -1):
        for s2 in (1, -1):
            for v in _perm_ciclicas(ZERO, (s1, 0), (s2 * PHI[0], s2 * PHI[1])):
                V.add(v)
    return sorted(V)


def vertices_dodecaedro():
    V = set()
    for s in product((1, -1), repeat=3):
        V.add(tuple((x, 0) for x in s))
    for s1 in (1, -1):
        for s2 in (1, -1):
            for v in _perm_ciclicas(ZERO, (s1 * INV_PHI[0], s1 * INV_PHI[1]),
                                    (s2 * PHI[0], s2 * PHI[1])):
                V.add(v)
    return sorted(V)


def z_d2(u, w, d=3):
    s = ZERO
    for k in range(d):
        diff = sub(u[k], w[k])
        s = add(s, mul(diff, diff))
    return s


def grafo_distancias(V, d2, grados, d=3):
    n = len(V)
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if z_d2(V[i], V[j], d) == d2:
                adj[i].add(j)
                adj[j].add(i)
    for i in range(n):
        assert len(adj[i]) == grados, (i, len(adj[i]))
    E = [(i, j) for i in range(n) for j in adj[i] if i < j]
    return adj, E


# ---------------------------------------------------------------------------
# Rigidez primitiva general (d = 3) y truncacion de un vertice
# ---------------------------------------------------------------------------
def filas_rigidez_primitivas_d(M, E, d):
    from math import gcd
    filas = []
    for i, j in E:
        diff = []
        g = 0
        for k in range(d):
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
                row[d * i + k] = (a, b)
                row[d * j + k] = (-a, -b)
        filas.append(row)
    return filas


def truncar_d(V, adj, E, v, num, den, d2_vf, d):
    n = len(V)
    idx = {}
    W = []
    for i in range(n):
        if i == v:
            continue
        idx[i] = len(W)
        W.append(tuple((den * x[0], den * x[1]) for x in V[i]))
    cuts = {}
    for u in sorted(adj[v]):
        cuts[u] = len(W)
        W.append(tuple(
            add(((den - num) * V[v][k][0], (den - num) * V[v][k][1]),
                (num * V[u][k][0], num * V[u][k][1]))
            for k in range(d)))
    newE = []
    for i, j in E:
        if i == v or j == v:
            continue
        newE.append((idx[i], idx[j]))
    for u in sorted(adj[v]):
        newE.append((idx[u], cuts[u]))
    vf = [(u, w) for u, w in
          ((a, b) for a in sorted(adj[v]) for b in sorted(adj[v]) if a < b)
          if z_d2(V[u], V[w], d) == d2_vf]
    for u, w in vf:
        newE.append((cuts[u], cuts[w]))
    return W, newE, len(vf)


# ---------------------------------------------------------------------------
# Rango exacto sobre Q(phi) por realificacion 2m x 2n y Fraction
# ---------------------------------------------------------------------------
def rango_Q_phi(filas, nv, d):
    m = len(filas)
    n = d * nv
    B = [[0] * (2 * n) for _ in range(2 * m)]
    for r, row in enumerate(filas):
        for c, (a, b) in row.items():
            B[2 * r][2 * c] = a
            B[2 * r][2 * c + 1] = b
            B[2 * r + 1][2 * c] = b
            B[2 * r + 1][2 * c + 1] = a + b
    A = [[Fraction(x) for x in row] for row in B]
    rank = 0
    ncol = 2 * n
    for c in range(ncol):
        piv = None
        for i in range(rank, 2 * m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        pivrow = A[rank]
        inv = Fraction(1, 1) / pivrow[c]
        if inv != 1:
            A[rank] = [x * inv for x in pivrow]
            pivrow = A[rank]
        for i in range(2 * m):
            if i != rank and A[i][c] != 0:
                f = A[i][c]
                row = A[i]
                A[i] = [row[j] - f * pivrow[j] for j in range(2 * n)]
        rank += 1
        if rank == 2 * m:
            break
    assert rank % 2 == 0, rank
    return rank // 2


# ---------------------------------------------------------------------------
# Rango mod 5 en 3D (y duales F_5[pi]/(pi^2)), generalizando clase5.py
# ---------------------------------------------------------------------------
def rango_mod5_d(M, E, d=3, p=5, r=3):
    rows = []
    for i, j in E:
        row = {}
        vi, vj = M[i], M[j]
        for k in range(d):
            c = ((vi[k][0] - vj[k][0])
                 + (vi[k][1] - vj[k][1]) * r) % p
            if c:
                row[d * i + k] = c
                row[d * j + k] = (-c) % p
        rows.append(row)
    return _eliminar_f5(rows, p)


def rango_mod5_dual_d(M, E, d=3, p=5, r=3):
    n = d * len(M)
    rows = []
    for i, j in E:
        top = {}
        bot = {}
        vi, vj = M[i], M[j]
        for k in range(d):
            da = vi[k][0] - vj[k][0]
            db = vi[k][1] - vj[k][1]
            c0 = (da + r * db) % p
            c1 = db % p
            for col, sgn in ((d * i + k, 1), (d * j + k, -1)):
                if c0:
                    top[col] = (top.get(col, 0) + sgn * c0) % p
                    bot[n + col] = (bot.get(n + col, 0) + sgn * c0) % p
                if c1:
                    bot[col] = (bot.get(col, 0) + sgn * c1) % p
        rows.append({c: v for c, v in top.items() if v})
        rows.append({c: v for c, v in bot.items() if v})
    return _eliminar_f5(rows, p)


def perfil_exponentes(comp, max2=4, maxpi=2):
    v2 = [0] * max2
    vpi = [0] * maxpi
    for a, b in comp:
        assert 0 <= a < max2 and 0 <= b < maxpi, (a, b)
        v2[a] += 1
        vpi[b] += 1
    return v2, vpi


# ---------------------------------------------------------------------------
# Tareas
# ---------------------------------------------------------------------------
D2_ICOSA = (4, 0)
D2_DODECA = (8, -4)
D2_VF = (4, 0)


def tarea_0():
    print("\n[0] Geometria exacta de H3 en Z[phi]^3")
    Vi = vertices_icosaedro()
    Vd = vertices_dodecaedro()
    assert len(Vi) == 12 and len(Vd) == 20
    adji, Ei = grafo_distancias(Vi, D2_ICOSA, 5)
    adjd, Ed = grafo_distancias(Vd, D2_DODECA, 3)
    assert len(Ei) == 30 and len(Ed) == 30
    # Todas las distancias al cuadrado toman valores exactos esperados.
    def distancias(V):
        out = set()
        for i in range(len(V)):
            for j in range(i + 1, len(V)):
                out.add(z_d2(V[i], V[j]))
        return out
    di = distancias(Vi)
    dd = distancias(Vd)
    assert D2_ICOSA in di and D2_DODECA in dd and D2_VF in dd
    print("  icosaedro:  V=12 E=30 grado=5  arista^2=%s  clases_dist=%d"
          % (fmt_elem(D2_ICOSA), len(di)))
    print("  dodecaedro: V=20 E=30 grado=3  arista^2=%s  clases_dist=%d"
          % (fmt_elem(D2_DODECA), len(dd)))
    print("  vecinos de un vertice en figura de vertice: d^2=%s (H3)"
          % fmt_elem(D2_VF))
    return (Vi, adji, Ei), (Vd, adjd, Ed)


def fmt_elem(x):
    a, b = x
    if b == 0:
        return str(a)
    if a == 0:
        return ("phi" if b == 1 else "-phi" if b == -1 else "%d*phi" % b)
    return "%d + %d*phi" % (a, b) if b > 0 else "%d - %d*phi" % (a, -b)


def analizar(nombre, M, E):
    d = 3
    nv = len(M)
    assert all(len(v) == d for v in M)
    filas = filas_rigidez_primitivas_d(M, E, d)
    rank_q = rango_Q_phi(filas, nv, d)
    comp, etapas = snf_global(filas, rank_q)
    v2, vpi = perfil_exponentes(comp)
    assert sum(v2) == rank_q and sum(vpi) == rank_q
    loc2 = perfil_local_2(filas, K=4)
    assert loc2 == v2, (nombre, loc2, v2)
    c0 = rango_mod5_d(M, E, d)
    dual = rango_mod5_dual_d(M, E, d)
    c1 = vpi[1]
    assert c0 == vpi[0], (nombre, c0, vpi[0])
    assert dual == 2 * c0 + c1, (nombre, dual, 2 * c0 + c1)
    assert rank_q - c0 - c1 == sum(vpi[2:])
    return {
        "nombre": nombre, "V": nv, "E": len(E),
        "rank": rank_q, "libre": d * nv - rank_q,
        "comp": comp, "v2": v2, "vpi": vpi,
        "loc2": loc2, "c0": c0, "c1": c1, "dual": dual,
        "etapas": etapas,
    }


def tarea_1(ico, dod):
    print("\n[1] Rigidez primitiva, truncacion t=1/2 y SNF global sobre Z[phi]")
    (Vi, adji, Ei), (Vd, adjd, Ed) = ico, dod
    Tis, Eis, nvfi = truncar_d(Vi, adji, Ei, 0, 1, 2, D2_VF, 3)
    Tds, Eds, nvfd = truncar_d(Vd, adjd, Ed, 0, 1, 2, D2_VF, 3)
    assert (len(Vi), len(Ei)) == (12, 30)
    assert (len(Vd), len(Ed)) == (20, 30)
    assert nvfi == 5 and nvfd == 3
    assert (len(Tis), len(Eis)) == (16, 35)
    assert (len(Tds), len(Eds)) == (22, 33)
    print("  truncacion de un vertice:")
    print("    icosaedro:  V 12->16  E 30->35  (vf=%d)" % nvfi)
    print("    dodecaedro: V 20->22  E 30->33  (vf=%d)" % nvfd)
    piezas = [
        ("icosa base", Vi, Ei),
        ("icosa trunc", Tis, Eis),
        ("dodeca base", Vd, Ed),
        ("dodeca trunc", Tds, Eds),
    ]
    resultados = {}
    for nombre, M, E in piezas:
        r = analizar(nombre, M, E)
        resultados[nombre] = r
        print("  %-13s V=%2d E=%2d rank_Q=%2d libre=%2d"
              % (nombre, r["V"], r["E"], r["rank"], r["libre"]))
        print("    SNF global: %s" % fmt_cadena(r["comp"]))
        print("    Z_2=%s ; Z_pi=%s"
              % (fmt_polinomio(r["v2"]), fmt_polinomio(r["vpi"])))
        print("    local_2=%s OK; mod5 c0=%d dual=%d c1=%d"
              % (r["loc2"], r["c0"], r["dual"], r["c1"]))
    return resultados


def tarea_2(res):
    print("\n[2] Lectura P1: torsion pi = phi - 3 en H3 (base y truncados)")
    esperado = {
        "icosa base":  ("1^17 | 2^10 | 4 | 8 | 8*pi", [17, 10, 1, 2], [29, 1]),
        "icosa trunc": ("1^22 | 2^12 | 4", [22, 12, 1, 0], [35, 0]),
        "dodeca base": ("1^25 | 2^5", [25, 5, 0, 0], [30, 0]),
        "dodeca trunc": ("1^27 | 2^6", [27, 6, 0, 0], [33, 0]),
    }
    for nombre in ("icosa base", "dodeca base", "icosa trunc", "dodeca trunc"):
        r = res[nombre]
        cadena, v2e, vpie = esperado[nombre]
        assert fmt_cadena(r["comp"]) == cadena, (nombre, fmt_cadena(r["comp"]))
        assert r["v2"] == v2e and r["vpi"] == vpie, nombre
        tiene = any(bb >= 1 for _, bb in r["comp"])
        print("  %-13s: pi presente=%s ; Z_pi=%s"
              % (nombre, "SI" if tiene else "NO", fmt_polinomio(r["vpi"])))
    assert any(bb >= 1 for _, bb in res["icosa base"]["comp"])
    for nombre in ("dodeca base", "icosa trunc", "dodeca trunc"):
        assert all(bb == 0 for _, bb in res[nombre]["comp"]), nombre
    print("  Respuesta P1: la torsion pi YA aparece en H3 base"
          " (icosaedro, no dodecaedro); no se atribuye solo a H4.")
    print("  La truncacion del icosaedro pierde la clase pi; la del"
          " dodecaedro no la tiene ni antes ni despues.")
    print("  Los cuatro objetos tienen rango exacto y cadena solo en"
          " (2) y (pi): ningun otro primo de torsion.")
    print("  Alcance: estos 4 objetos, vertice 0, t=1/2; no se extrapola"
          " a otros poliedros, dimensiones ni anillos.")


def main():
    print("perfil_truncacion_h3_phi.py — P1: H3 en Z[phi] (icosa/dodeca)")
    print("=" * 74)
    ico, dod = tarea_0()
    res = tarea_1(ico, dod)
    tarea_2(res)
    print("\nTODO OK: perfil_truncacion_h3_phi.py")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Validaciones exactas de la enmienda v1.2.0 (fuera de CLI y certificado).

Solo `int`, `fractions.Fraction`, aritmetica exacta en Z[phi] y un
generador congruencial lineal con semilla fija (sin `random`, sin reloj,
sin floats y sin red). No lo ejecuta `rango_exacto.py` ni forma parte del
certificado exacto; verifica:

- el exacto optimizado (`rango_bareiss`, `rango_phi_exacto`) contra los
  oraculos v1.1.0 incrustados, contra `Fraction`/`dense_snf` en matrices
  aleatorias y contra `snf_diag`/`snf_global_auto` en el banco de 29;
- la poda/parada temprana modular v1.2.0 contra el pipeline v1.1.0
  (mismos primos y refinamiento k<=2) en matrices aleatorias y en el
  banco: mismo rango exacto, todo certificado modular emitido coincide
  con el oraculo v1.1.0 y es de rango pleno (ningun falso positivo); la
  poda puede acortar la etapa modular y caer al exacto donde v1.1.0
  habria certificado tras el refinamiento k=2 o en un primo posterior,
  conservando el rango;
- que (c) reproduce los 29 rangos, que los 5 casos de F caen a fallback
  exacto con los intentos podados esperados, que los 24 casos de rango
  pleno del banco certifican por via modular y que los certificados
  `padic_p2`/`padic_p2_phi` se cubren con sinteticos como en v1.1.0;
- que los modulos exactos y validadores no usan `float`, reloj, red ni
  aleatoriedad (comprobacion AST determinista).
"""

import ast
import json
import os
from fractions import Fraction

from exacto.bancos import construir_banco
from exacto.fallback_exacto import (
    rango_bareiss as rango_bareiss_v120,
    rango_phi_exacto as rango_phi_exacto_v120,
)
from exacto.modular import (
    RAICES_P2_11,
    rango_mod_p,
    rango_phi_modular,
    rango_phi_raiz,
    rho_mod_p2,
)
from exacto.perfil_raices_realizabilidad import snf_diag
from exacto.perfil_truncacion_4d_snf_global import (
    ONE,
    ZERO,
    dense_snf,
    div2,
    div_pi,
    is_unit,
    mul,
    snf_global_auto,
    sub,
    unit_inv,
)
from rango_exacto import (
    _rango_exacto_phi_con_n,
    certificar_entrada,
    rango_exacto_entero,
)
from validar_v11 import SEMILLA, Azar, rango_fraction


# ---------------------------------------------------------------------------
# Oraculos v1.1.0 incrustados (commit v1.1.0, exacto/fallback_exacto.py)
# ---------------------------------------------------------------------------
def rango_bareiss_v110(M):
    """Rango exacto entero v1.1.0: Bareiss con primer pivote no nulo."""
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


def _reduce_row_v110(row, basis_cols, basis_rows):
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


def _find_unit_v110(row):
    best = None
    for c, v in row.items():
        if is_unit(v) and (best is None or c < best):
            best = c
    return best


def rango_phi_exacto_v110(filas, m=None, n=None):
    """Rango exacto en Z[phi] v1.1.0 (oraculo de referencia)."""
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
                _reduce_row_v110(row, basis_cols, basis_rows)
                if not row:
                    continue
                cu = _find_unit_v110(row)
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
    r = rango_bareiss_v110(R2)
    assert r % 2 == 0, r
    return len(basis_cols) + r // 2


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _dense_phi(filas, m, n):
    return [[filas[i].get(c, ZERO) for c in range(n)] for i in range(m)]


def _filas_phi(azar, m, n):
    filas = []
    for _ in range(m):
        d = {}
        for c in range(n):
            a = azar.entre(-3, 3)
            b = azar.entre(-3, 3)
            if a or b:
                d[c] = (a, b)
        filas.append(d)
    return filas


def _matriz_entera(azar, m, n):
    return [[azar.entre(-6, 6) for _ in range(n)] for _ in range(m)]


def _ordenes_enteros():
    return (11, 2, 3)


def _pipeline_v110_entero(M, exact_fn):
    """Pipeline v1.1.0 entero sin poda, con exact_fn como fallback."""
    m = len(M)
    n = len(M[0]) if m else 0
    minmn = m if m < n else n
    if minmn == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    intentos = 0
    for p in _ordenes_enteros():
        r1 = rango_mod_p(M, p)
        intentos += 1
        if r1 == minmn:
            return {"rango": r1, "certificado": "mod_p", "primo": p,
                    "raices": None, "intentos": intentos}
        r2 = rho_mod_p2(M, p)
        intentos += 1
        if r2 == minmn:
            return {"rango": r2, "certificado": "padic_p2", "primo": p,
                    "raices": None, "intentos": intentos}
    return {"rango": exact_fn(M), "certificado": "exacto", "primo": None,
            "raices": None, "intentos": intentos}


def _pipeline_v110_phi(filas, m, n, exact_fn):
    """Pipeline v1.1.0 en Z[phi] sin poda, con exact_fn como fallback."""
    minmn = m if m < n else n
    if minmn == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    intentos = 0
    for p in _ordenes_enteros():
        if p == 11:
            r_a = rango_phi_raiz(filas, 11, 4)
            intentos += 1
            r_b = rango_phi_raiz(filas, 11, 8)
            intentos += 1
            r_mod = r_a if r_a >= r_b else r_b
            raices = [4, 8]
        else:
            r_mod = rango_phi_modular(filas, p)
            intentos += 1
            raices = None
        if r_mod == minmn:
            return {"rango": r_mod, "certificado": "mod_p_phi",
                    "primo": p, "raices": raices, "intentos": intentos}
        if p == 11:
            r_p1 = rho_mod_p2_phi_raiz(filas, 11, RAICES_P2_11[0])
            intentos += 1
            r_p2 = rho_mod_p2_phi_raiz(filas, 11, RAICES_P2_11[1])
            intentos += 1
            r_pad = r_p1 if r_p1 >= r_p2 else r_p2
            raices = list(RAICES_P2_11)
        else:
            r_pad = rho_phi_p2_inert(filas, p)
            intentos += 1
            raices = None
        if r_pad == minmn:
            return {"rango": r_pad, "certificado": "padic_p2_phi",
                    "primo": p, "raices": raices, "intentos": intentos}
    return {"rango": exact_fn(filas, m, n),
            "certificado": "exacto_phi", "primo": None,
            "raices": None, "intentos": intentos}


# Import aliases tardios para mantener legible el oraculo v1.1.0.
from exacto.modular import (  # noqa: E402
    rho_phi_p2_inert,
    rho_phi_p2_raiz as rho_mod_p2_phi_raiz,
)


def _comprobar_pipeline(cur, orc, exacto):
    assert cur["rango"] == exacto == orc["rango"], (cur, orc, exacto)
    assert cur["certificado"] == orc["certificado"], (cur, orc)
    if cur["certificado"] in ("mod_p", "padic_p2",
                              "mod_p_phi", "padic_p2_phi"):
        assert cur == orc, (cur, orc)
        assert cur["rango"] == min(cur["m"], cur["n"]) if "m" in cur else True
    else:
        assert cur["intentos"] <= orc["intentos"], (cur, orc)


def _certificar_int_pipeline(M, exact_fn=None):
    """Pipeline v1.2.0 + metadatos m/n para validacion.

    La poda v1.2.0 puede acortar la etapa modular y caer al exacto en
    matrices donde v1.1.0 habria certificado tras el refinamiento k=2 o
    en un primo posterior (nunca al reves). Todo certificado modular
    emitido debe coincidir con el oraculo v1.1.0 y ser de rango pleno;
    toda caida al exacto debe conservar el rango exacto.
    """
    exact = rango_fraction(M) if exact_fn is None else exact_fn(M)
    cur = rango_exacto_entero(M)
    orc = _pipeline_v110_entero(M, rango_bareiss_v110)
    assert cur["rango"] == exact == orc["rango"], (cur, orc, exact)
    if cur["certificado"] in ("mod_p", "padic_p2"):
        assert cur == orc, (cur, orc)
        assert cur["rango"] == min(len(M), len(M[0]) if M else 0)
    else:
        assert cur["certificado"] == "exacto", cur
        assert cur["intentos"] <= orc["intentos"], (cur, orc)
    return cur


def _certificar_phi_pipeline(filas, m, n, exact_fn=None):
    exact = (len(dense_snf(_dense_phi(filas, m, n)))
             if exact_fn is None else exact_fn(filas, m, n))
    cur = _rango_exacto_phi_con_n(filas, m, n)
    orc = _pipeline_v110_phi(filas, m, n, rango_phi_exacto_v110)
    assert cur["rango"] == exact == orc["rango"], (cur, orc, exact)
    if cur["certificado"] in ("mod_p_phi", "padic_p2_phi"):
        assert cur == orc, (cur, orc)
        assert cur["rango"] == min(m, n)
    else:
        assert cur["certificado"] == "exacto_phi", cur
        assert cur["intentos"] <= orc["intentos"], (cur, orc)
    return cur


def validar_exacto_aleatorio(azar):
    """Exacto optimizado contra oraculos v1.1.0/Fraction/dense_snf."""
    n_int = 0
    for m in range(1, 5):
        for n in range(1, 5):
            for _ in range(8):
                M = _matriz_entera(azar, m, n)
                rf = rango_fraction(M)
                a = rango_bareiss_v120(M)
                b = rango_bareiss_v110(M)
                assert a == b == rf, (m, n, M, a, b, rf)
                n_int += 1
    for M in ([[0, 0], [0, 0]], [[1, 2], [2, 4]],
              [[0], [0], [0]], [[0, 0, 0]],
              [[2, 4, 6], [1, 2, 3]],
              [[11, 0, 0], [0, 1, 0], [0, 0, 1]]):
        rf = rango_fraction(M)
        assert (rango_bareiss_v120(M) == rango_bareiss_v110(M) == rf)
        n_int += 1
    n_phi = 0
    for m in range(1, 4):
        for n in range(1, 4):
            for _ in range(8):
                filas = _filas_phi(azar, m, n)
                esperado = len(dense_snf(_dense_phi(filas, m, n)))
                a = rango_phi_exacto_v120(filas, m, n)
                b = rango_phi_exacto_v110(filas, m, n)
                assert a == b == esperado, (m, n, filas, a, b, esperado)
                n_phi += 1
    especiales_phi = [
        ([{0: (2, 0), 1: (0, 2)}], 1, 2),
        ([{0: (22, 0), 1: (0, 11)}], 1, 2),
        ([{0: (1, 1), 1: (3, 0)}, {0: (1, 1), 1: (3, 0)}], 2, 2),
        ([{0: (0, 0)}, {}], 2, 1),
    ]
    for filas, m, n in especiales_phi:
        esperado = len(dense_snf(_dense_phi(filas, m, n)))
        assert (rango_phi_exacto_v120(filas, m, n)
                == rango_phi_exacto_v110(filas, m, n)
                == esperado)
        n_phi += 1
    return n_int, n_phi


def validar_poda_aleatoria(azar):
    """Poda/orden v1.2.0 contra pipeline v1.1.0 sin falsos positivos."""
    n_int = 0
    n_phi = 0
    n_poda_int = 0
    n_poda_phi = 0
    for m in range(1, 5):
        for n in range(1, 5):
            for _ in range(3):
                M = _matriz_entera(azar, m, n)
                cur = _certificar_int_pipeline(M)
                if cur["certificado"] == "mod_p":
                    assert cur["rango"] == min(m, n)
                n_int += 1
    # Matrices de rango alto pero deficiente: disparan la parada temprana.
    for k in (4, 5, 6):
        M = [[1 if i == j else 0 for j in range(k)] for i in range(k - 1)]
        M.append([1 if j < k - 1 else 0 for j in range(k)])
        cur = _certificar_int_pipeline(M)
        assert cur["rango"] == k - 1 and cur["certificado"] == "exacto"
        assert cur["intentos"] == 1
        n_int += 1
        n_poda_int += 1
    # Filas/columnas nulas y rango 0 no deben certificar mal.
    for M in ([[0, 0], [0, 0]], [[0, 0, 0]], [[1, 2], [2, 4]]):
        cur = _certificar_int_pipeline(M)
        assert cur["rango"] == rango_fraction(M)
        n_int += 1
    # Enteros con refinamiento p-adico sintetico (no podado).
    for M, esperado in (([[66, 0], [0, 1]], 2), ([[11, 0], [0, 1]], 2)):
        cur = _certificar_int_pipeline(M)
        assert cur["rango"] == esperado
        assert cur["certificado"] == "padic_p2"
        n_int += 1

    for m in range(1, 4):
        for n in range(1, 4):
            for _ in range(3):
                filas = _filas_phi(azar, m, n)
                cur = _certificar_phi_pipeline(filas, m, n)
                if cur["certificado"] == "mod_p_phi":
                    assert cur["rango"] == min(m, n)
                n_phi += 1
    # Z[phi] rango alto deficiente: parada temprana y fallback exacto.
    for k in (4, 5):
        filas = []
        for i in range(k - 1):
            filas.append({i: (1, 0)})
        filas.append({j: (1, 0) for j in range(k - 1)})
        cur = _certificar_phi_pipeline(filas, k, k)
        assert cur["rango"] == k - 1
        assert cur["certificado"] == "exacto_phi"
        assert cur["intentos"] == 2
        n_phi += 1
        n_poda_phi += 1
    # Z[phi] sinteticos con certificado padico (tambien influyen en 2 y 3).
    for n_filas, esperado, primo in (
            ([[[0, 11, 0]], [[1, 1, 0]]], 2, 11),
            ([[[0, 242, 0]], [[1, 1, 0]]], 2, 2)):
        filas = []
        for row in n_filas:
            filas.append({col: (a, b) for col, a, b in row})
        cur = _certificar_phi_pipeline(filas, len(filas), 2)
        assert cur["rango"] == esperado
        assert cur["certificado"] == "padic_p2_phi"
        assert cur["primo"] == primo
        n_phi += 1
    assert n_poda_int >= 3 and n_poda_phi >= 2
    return n_int, n_phi, n_poda_int, n_poda_phi


def validar_banco(banco, gt):
    """Banco de 29: exacto, poda, certificados y oraculos v1.1.0."""
    v110_rank = {}
    v120_rank = {}
    snf_rank = {}
    cur_res = {}
    for caso in banco:
        cid = caso["id"]
        if caso["tipo"] == "int":
            M = caso["M"]
            r_snf = len(snf_diag(M))
            r_v120 = rango_bareiss_v120(M)
            r_v110 = rango_bareiss_v110(M)
            obj = {"id": cid, "tipo": "int", "m": caso["m"],
                   "n": caso["n"], "M": M}
        else:
            filas = caso["filas"]
            r_snf = len(snf_global_auto(filas)[0])
            r_v120 = rango_phi_exacto_v120(filas, caso["m"], caso["n"])
            r_v110 = rango_phi_exacto_v110(filas, caso["m"], caso["n"])
            obj = {"id": cid, "tipo": "phi", "m": caso["m"],
                   "n": caso["n"],
                   "filas": [[[c, int(v[0]), int(v[1])]
                              for c, v in row.items()]
                             for row in filas]}
        assert r_v120 == r_v110 == r_snf == gt[cid], (
            cid, r_v120, r_v110, r_snf, gt[cid])
        v120_rank[cid] = r_v120
        v110_rank[cid] = r_v110
        snf_rank[cid] = r_snf
        cur_res[cid] = certificar_entrada(obj)

    estados = {}
    for caso in banco:
        cid = caso["id"]
        cur = cur_res[cid]
        assert cur["rango"] == gt[cid], (cid, cur, gt[cid])
        assert cur["rango"] == v120_rank[cid] == v110_rank[cid] == snf_rank[cid]
        minmn = min(caso["m"], caso["n"])
        if gt[cid] == minmn:
            assert cur["certificado"] in ("mod_p", "padic_p2",
                                          "mod_p_phi", "padic_p2_phi")
            assert cur["rango"] == minmn
        else:
            esperado = "exacto_phi" if caso["tipo"] == "phi" else "exacto"
            assert cur["certificado"] == esperado, (cid, cur)
        # Oráculo v1.1.0: misma ruta modular y fallback exacto v1.1.0
        if caso["tipo"] == "int":
            orc = _pipeline_v110_entero(
                caso["M"], lambda M2, r=v110_rank[cid]: r)
        else:
            orc = _pipeline_v110_phi(
                caso["filas"], caso["m"], caso["n"],
                lambda filas2, m2, n2, r=v110_rank[cid]: r)
        assert cur["rango"] == orc["rango"], (cid, cur, orc)
        assert cur["certificado"] == orc["certificado"], (cid, cur, orc)
        if cur["certificado"] in ("mod_p", "padic_p2",
                                  "mod_p_phi", "padic_p2_phi"):
            for k in ("rango", "certificado", "primo", "raices",
                      "intentos"):
                assert cur[k] == orc[k], (cid, k, cur, orc)
        else:
            assert cur["intentos"] <= orc["intentos"], (cid, cur, orc)
        estados[(cur["certificado"], cur["intentos"])] = (
            estados.get((cur["certificado"], cur["intentos"]), 0) + 1)

    esperado_estados = {
        ("mod_p", 1): 24,
        ("exacto", 1): 3,
        ("exacto_phi", 2): 2,
    }
    assert estados == esperado_estados, estados
    fallbacks = {cid for cid in cur_res
                 if cur_res[cid]["certificado"] in ("exacto", "exacto_phi")}
    assert fallbacks == {"rig_16", "rig_24", "rig_600_base",
                         "rig_600_trunc", "z12_half"}, fallbacks
    # Certificados sinteticos con los mismos nombres que v1.1.0.
    sint = {
        "[[1,0,0],[0,2,0],[0,0,3]]": ("mod_p", 3, 1, 11),
        "[[66,0],[0,1]]": ("padic_p2", 2, 2, 11),
        "[[1,2],[2,4]]": ("exacto", 1, 6, None),
    }
    for texto, (cert, rango, intentos, primo) in sint.items():
        res = certificar_entrada(json.loads(texto))
        assert res["certificado"] == cert, (texto, res)
        assert res["rango"] == rango and res["intentos"] == intentos
        assert res["primo"] == primo
    phi_sint = (
        ('{"tipo":"phi","n":2,"filas":[[[0,1,0]],[[1,1,0]]]}',
         "mod_p_phi", 2, 2, 11, [4, 8]),
        ('{"tipo":"phi","n":2,"filas":[[[0,1,0]],[[0,1,0]]]}',
         "exacto_phi", 1, 8, None, None),
        ('{"tipo":"phi","n":2,"filas":[[[0,11,0]],[[1,1,0]]]}',
         "padic_p2_phi", 2, 4, 11, [37, 85]),
        ('{"tipo":"phi","n":2,"filas":[[[0,242,0]],[[1,1,0]]]}',
         "padic_p2_phi", 2, 6, 2, None),
    )
    for texto, cert, rango, intentos, primo, raices in phi_sint:
        res = certificar_entrada(json.loads(texto))
        assert res["certificado"] == cert, (texto, res)
        assert res["rango"] == rango and res["intentos"] == intentos
        assert res["primo"] == primo and res["raices"] == raices
    return len(cur_res), len(fallbacks)


def validar_estatico():
    """Comprobacion AST: cero float, reloj, red o aleatoriedad."""
    aqui = os.path.dirname(os.path.abspath(__file__))
    rutas = []
    base_exacto = os.path.join(aqui, "exacto")
    for fn in sorted(os.listdir(base_exacto)):
        if fn.endswith(".py"):
            rutas.append(os.path.join("exacto", fn))
    for fn in ("rango_exacto.py", "validar_v11.py", "validar_v12.py"):
        rutas.append(fn)
    prohibidos_import = {"time", "datetime", "random", "socket",
                         "urllib", "http", "requests", "numpy"}
    prohibidos_nombre = {"float", "complex", "time", "datetime", "random"}
    for rel in rutas:
        ruta = os.path.join(aqui, rel)
        with open(ruta, "r", encoding="utf-8") as f:
            arbol = ast.parse(f.read(), filename=rel)
        for nodo in ast.walk(arbol):
            if (isinstance(nodo, ast.Constant)
                    and type(nodo.value).__name__ == "float"):
                raise AssertionError("float constante en %s" % rel)
            if isinstance(nodo, ast.Name) and nodo.id in prohibidos_nombre:
                raise AssertionError("nombre prohibido %s en %s" % (nodo.id, rel))
            if isinstance(nodo, ast.Import):
                for alias in nodo.names:
                    raiz = alias.name.split(".")[0]
                    if raiz in prohibidos_import:
                        raise AssertionError("import prohibido %s en %s"
                                             % (alias.name, rel))
            if isinstance(nodo, ast.ImportFrom):
                raiz = (nodo.module or "").split(".")[0]
                if raiz in prohibidos_import:
                    raise AssertionError("import prohibido %s en %s"
                                         % (nodo.module, rel))
    return len(rutas)


def main():
    aqui = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(aqui, "resultados", "ground_truth.json"),
              "r", encoding="utf-8") as f:
        gt = json.load(f, parse_float=Fraction)
    banco = construir_banco()
    azar = Azar(SEMILLA)
    a1, a2 = validar_exacto_aleatorio(azar)
    p1, p2, q1, q2 = validar_poda_aleatoria(azar)
    b1, b2 = validar_banco(banco, gt)
    e1 = validar_estatico()
    print("validar_v12: exacto_random=int:%d+phi:%d poda_random=int:%d+phi:%d"
          " poda_disparada=int:%d+phi:%d banco=%d fallbacks=%d staticos=%d OK"
          % (a1, a2, p1, p2, q1, q2, b1, b2, e1))
    print("TODO OK: validar_v12.py")


if __name__ == "__main__":
    main()

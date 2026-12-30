#!/usr/bin/env python3
"""rango_exacto.py — certificador exacto de rango (H1+H2).

Aritmetica exacta unicamente (int, sin float, sin reloj, sin red, sin
aleatoriedad). Implementa el metodo (c) del preregistro H1+H2:

- Matrices enteras densas:
   1. rango sobre F_p para p en (11, 2, 3);
   2. si no es rango pleno, rango sobre Z/p^2 para el mismo p;
   3. si ningun filtro certifica rango pleno, SNF exacta (snf_diag).
- Matrices en Z[phi] (filas dispersas, phi^2 = phi + 1):
   1. rango modular en F_11[phi]/(phi^2-phi-1) por las dos raices
      (phi -> 4 y phi -> 8), tomando el maximo;
   2. rango sobre F_p[phi]/(phi^2-phi-1) para p en (2, 3) (cuerpo F_{p^2});
   3. si ningun filtro certifica rango pleno, SNF exacta (snf_global_auto;
      si aparecen primos de torsion distintos de 2 y pi = phi - 3, SNF
      euclidea densa exacta sobre todo Z[phi]).

Un certificado modular se emite solo cuando el rango modular baja hasta el
minimo de las dimensiones; en ese caso el rango exacto es pleno y queda
certificado. En cualquier otro caso se calcula la SNF exacta completa.
La salida es JSON determinista; no contiene rutas ni marcas temporales.

Uso:
    python3 -B rango_exacto.py --entrada matriz.json
    python3 -B rango_exacto.py --entrada - < matriz.json
"""

import argparse
import json
import sys

from exacto.modular import (
    rango_mod_p,
    rango_phi_modular,
    rango_phi_raiz,
)
from exacto.perfil_familias_invariantes import rho_mod_pk
from exacto.perfil_raices_realizabilidad import snf_diag
from exacto.perfil_truncacion_4d_snf_global import dense_snf, snf_global_auto

PRIMOS_ENTEROS = (11, 2, 3)
PRIMOS_PHI = (11, 2, 3)


def _prohibir_float(texto):
    raise ValueError("se prohiben numeros no enteros en la entrada: %s" % texto)


def _prohibir_constante(texto):
    raise ValueError("se prohiben constantes no finitas en la entrada: %s" % texto)


def cargar_json_estricto(texto):
    """Parsea JSON rechazando floats, NaN e Infinity."""
    return json.loads(texto, parse_float=_prohibir_float,
                      parse_constant=_prohibir_constante)


def _validar_matriz_entera(M):
    if not isinstance(M, list):
        raise ValueError("M debe ser una lista de filas")
    m = len(M)
    if m == 0:
        return [], 0, 0
    n = None
    out = []
    for i, row in enumerate(M):
        if not isinstance(row, list):
            raise ValueError("fila %d no es lista" % i)
        if n is None:
            n = len(row)
        elif len(row) != n:
            raise ValueError("matriz no rectangular en fila %d" % i)
        rr = []
        for x in row:
            if type(x) is not int:
                raise ValueError("entrada no entera en fila %d" % i)
            rr.append(x)
        out.append(rr)
    return out, m, n


def _validar_filas_phi(filas_json, n):
    if not isinstance(filas_json, list):
        raise ValueError("filas debe ser una lista")
    if type(n) is not int or n < 0:
        raise ValueError("n debe ser entero no negativo")
    filas = []
    for i, row in enumerate(filas_json):
        if not isinstance(row, list):
            raise ValueError("fila %d no es lista" % i)
        d = {}
        for item in row:
            if not isinstance(item, list) or len(item) != 3:
                raise ValueError("entrada de fila %d debe ser [col,a,b]" % i)
            col, a, b = item
            if type(col) is not int or type(a) is not int or type(b) is not int:
                raise ValueError("entrada no entera en fila %d" % i)
            if col < 0 or col >= n:
                raise ValueError("columna fuera de rango en fila %d" % i)
            if col in d:
                raise ValueError("columna duplicada en fila %d" % i)
            d[col] = (a, b)
        filas.append(d)
    return filas


def rango_exacto_entero(M):
    """Rango exacto de una matriz entera densa con pipeline modular H2."""
    m = len(M)
    n = len(M[0]) if m else 0
    minmn = m if m < n else n
    if minmn == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    intentos = 0
    for p in PRIMOS_ENTEROS:
        r1 = rango_mod_p(M, p)
        intentos += 1
        if r1 == minmn:
            return {"rango": r1, "certificado": "mod_p", "primo": p,
                    "raices": None, "intentos": intentos}
        r2 = rho_mod_pk(M, p, 2)
        intentos += 1
        if r2 == minmn:
            return {"rango": r2, "certificado": "padic_p2", "primo": p,
                    "raices": None, "intentos": intentos}
    diag = snf_diag(M)
    return {"rango": len(diag), "certificado": "snf", "primo": None,
            "raices": None, "intentos": intentos}


def rango_exacto_phi(filas):
    """Rango exacto en Z[phi] de filas dispersas dict col -> (a, b)."""
    m = len(filas)
    if m == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    n = 0
    for row in filas:
        for c in row:
            if c + 1 > n:
                n = c + 1
    return _rango_exacto_phi_con_n(filas, m, n)


def _rango_snf_phi(filas, m, n):
    """Rango exacto en Z[phi] de filas dispersas.

    Se intenta primero la SNF global optimizada del par 600/120 (rapida
    cuando los factores de torsion solo usan 2 y pi = phi - 3). Si el
    anillo tiene otros primos, se usa la SNF euclidea densa, valida para
    todo Z[phi], para devolver el rango exacto.
    """
    try:
        comp, _etapas = snf_global_auto(filas)
        return len(comp)
    except AssertionError:
        matriz = [[filas[i].get(c, (0, 0)) for c in range(n)]
                  for i in range(m)]
        return len(dense_snf(matriz))


def _rango_exacto_phi_con_n(filas, m, n):
    minmn = m if m < n else n
    if minmn == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    intentos = 0
    for p in PRIMOS_PHI:
        if p == 11:
            r1 = rango_phi_raiz(filas, 11, 4)
            intentos += 1
            r2 = rango_phi_raiz(filas, 11, 8)
            intentos += 1
            r = r1 if r1 >= r2 else r2
            raices = [4, 8]
        else:
            r = rango_phi_modular(filas, p)
            intentos += 1
            raices = None
        if r == minmn:
            return {"rango": r, "certificado": "mod_p_phi", "primo": p,
                    "raices": raices, "intentos": intentos}
    return {"rango": _rango_snf_phi(filas, m, n),
            "certificado": "snf_phi", "primo": None,
            "raices": None, "intentos": intentos}


def certificar_entrada(obj):
    """Valida una entrada (lista densa o dict tipado) y certifica su rango.

    Entradas admitidas:
      - Matriz entera densa: [[a,b,...], ...]
      - {"tipo": "int", "M": [[...]], "id": opcional}
      - {"tipo": "phi", "n": n, "filas": [[[col,a,b],...],...],
         "id": opcional}

    Devuelve un dict determinista con rango, tipo de certificado y consumo
    de intentos del pipeline. No contiene rutas ni tiempos.
    """
    if isinstance(obj, list):
        cid = None
        tipo = "int"
        M, m, n = _validar_matriz_entera(obj)
        res = rango_exacto_entero(M)
    elif isinstance(obj, dict):
        cid = obj.get("id")
        if cid is not None and not isinstance(cid, str):
            raise ValueError("id debe ser texto o ausente")
        tipo = obj.get("tipo")
        if tipo == "int":
            if "M" not in obj:
                raise ValueError("falta M para tipo int")
            M, m, n = _validar_matriz_entera(obj["M"])
            if "m" in obj:
                if type(obj["m"]) is not int or obj["m"] != m:
                    raise ValueError("m no coincide con las filas")
            if "n" in obj:
                if type(obj["n"]) is not int or obj["n"] != n:
                    raise ValueError("n no coincide con las columnas")
            res = rango_exacto_entero(M)
        elif tipo == "phi":
            if "n" not in obj or "filas" not in obj:
                raise ValueError("faltan n o filas para tipo phi")
            n = obj["n"]
            filas = _validar_filas_phi(obj["filas"], n)
            m = len(filas)
            if "m" in obj:
                if type(obj["m"]) is not int or obj["m"] != m:
                    raise ValueError("m no coincide con las filas")
            minmn = m if m < n else n
            if minmn == 0:
                res = {"rango": 0, "certificado": "trivial", "primo": None,
                       "raices": None, "intentos": 0}
            else:
                res = _rango_exacto_phi_con_n(filas, m, n)
        else:
            raise ValueError("tipo debe ser 'int' o 'phi'")
    else:
        raise ValueError("entrada debe ser matriz densa o objeto tipado")
    minmn = m if m < n else n
    return {
        "id": cid,
        "tipo": tipo,
        "m": m,
        "n": n,
        "rango": res["rango"],
        "rango_pleno": bool(res["rango"] == minmn),
        "certificado": res["certificado"],
        "primo": res["primo"],
        "raices": res["raices"],
        "intentos": res["intentos"],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Rango exacto certificado (H1+H2) sin floats ni reloj.")
    ap.add_argument("--entrada", required=True,
                    help="ruta a JSON de matriz o '-' para stdin")
    args = ap.parse_args(argv)
    try:
        if args.entrada == "-":
            texto = sys.stdin.read()
        else:
            with open(args.entrada, "r", encoding="utf-8") as f:
                texto = f.read()
        obj = cargar_json_estricto(texto)
        out = certificar_entrada(obj)
    except (OSError, ValueError) as e:
        sys.stderr.write("error: %s\n" % e)
        return 2
    sys.stdout.write(json.dumps(out, sort_keys=True, separators=(",", ":"),
                                ensure_ascii=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

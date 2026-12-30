#!/usr/bin/env python3
"""rango_exacto.py — certificador exacto de rango (H1+H2, v1.2.0).

Aritmetica exacta unicamente (int, sin float, sin reloj, sin red, sin
aleatoriedad). Implementa el metodo (c) del preregistro H1+H2:

- Matrices enteras densas (orden fijo de primos 11, 2, 3):
   1. rango sobre F_p;
   2. si no es rango pleno, refinamiento rho_mod_p2 sobre Z/p^2;
   3. parada temprana v1.2.0: si el primer primo ya da un rango modular
      alto (r > min(m,n)//2) pero no pleno, se omite el refinamiento k=2
      y el resto de primos (intentos estructuralmente esteriles) y se
      pasa al fallback exacto;
   4. si ningun filtro certifica rango pleno, rango exacto por Bareiss
      fraccion-libre con pivoteo completo por tamano (rango_bareiss).
- Matrices en Z[phi] (filas dispersas, phi^2 = phi + 1):
   1. rango modular en F_11[phi]/(phi^2-phi-1) por las dos raices
      (phi -> 4 y phi -> 8), tomando el maximo; para p en (2, 3),
      rango sobre F_{p^2} = F_p[phi]/(phi^2-phi-1);
   2. si no es rango pleno, refinamiento p-adico k=2: para p=11 las
      raices levantadas phi -> 37 y phi -> 85 modulo 121; para p=2,3
      rho_phi_p2_inert sobre O/(p^2);
   3. misma parada temprana v1.2.0 que en enteros;
   4. si ningun filtro certifica rango pleno, rango exacto en Z[phi] por
      rango_phi_exacto (pivotes unidad indexados por columna base,
      promocion por 2/pi, realificacion y Bareiss).

Un certificado modular se emite solo cuando el rango modular alcanza el
minimo de las dimensiones; en ese caso un menor no nulo modulo p^k
certifica rango pleno exacto. En cualquier otro caso se calcula el rango
exacto con el fallback correspondiente. La salida es JSON determinista;
no contiene rutas ni marcas temporales.

Uso:
    python3 -B rango_exacto.py --entrada matriz.json
    python3 -B rango_exacto.py --entrada - < matriz.json
"""

import argparse
import json
import sys

from exacto.fallback_exacto import rango_bareiss, rango_phi_exacto
from exacto.modular import (
    RAICES_P2_11,
    rango_mod_p,
    rango_phi_modular,
    rango_phi_raiz,
    rho_mod_p2,
    rho_phi_p2_inert,
    rho_phi_p2_raiz,
)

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
        if r1 > minmn // 2:
            break
        r2 = rho_mod_p2(M, p)
        intentos += 1
        if r2 == minmn:
            return {"rango": r2, "certificado": "padic_p2", "primo": p,
                    "raices": None, "intentos": intentos}
    rank = rango_bareiss(M)
    return {"rango": rank, "certificado": "exacto", "primo": None,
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


def _rango_exacto_phi_con_n(filas, m, n):
    minmn = m if m < n else n
    if minmn == 0:
        return {"rango": 0, "certificado": "trivial", "primo": None,
                "raices": None, "intentos": 0}
    intentos = 0
    for p in PRIMOS_PHI:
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
            return {"rango": r_mod, "certificado": "mod_p_phi", "primo": p,
                    "raices": raices, "intentos": intentos}
        if r_mod > minmn // 2:
            break
        if p == 11:
            r_p1 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[0])
            intentos += 1
            r_p2 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[1])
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
    return {"rango": rango_phi_exacto(filas, m, n),
            "certificado": "exacto_phi", "primo": None,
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

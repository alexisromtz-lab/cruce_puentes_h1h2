#!/usr/bin/env python3
"""Trabajador aislado del benchmark H1+H2.

Recibe un caso desde la cache temporal (sin ground truth) y ejecuta el
metodo pedido: (a) SVD float64, (b) SNF exacta completa, (c) pipeline
modular con fallback. Devuelve por stdout un unico objeto JSON con el
rango, estado, tiempo y memoria pico (RUSAGE_SELF). Este archivo es capa
empirica: puede usar time, resource, numpy y float64 solo aqui.
"""

import argparse
import json
import math
import resource
import sys
import time


def _cargar(ruta):
    with open(ruta, "r", encoding="utf-8") as f:
        return json.load(f)


def _filas_desde_json(data):
    filas = []
    for row in data["filas"]:
        d = {}
        for col, a, b in row:
            d[col] = (a, b)
        filas.append(d)
    return filas


def ejecutar_a(data, con_svals):
    import numpy as np
    from fractions import Fraction

    tipo = data["tipo"]
    m = data["m"]
    n = data["n"]
    if tipo == "int":
        if "M_racional" in data:
            flat = data["M_racional"]
            vals = [float(Fraction(x[0], x[1])) for x in flat]
            A = np.array(vals, dtype=np.float64).reshape(m, n)
        else:
            A = np.array(data["M"], dtype=np.float64)
    else:
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        A = np.zeros((m, n), dtype=np.float64)
        for i, row in enumerate(data["filas"]):
            for col, a, b in row:
                A[i, col] = float(a) + float(b) * phi

    antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    s = np.linalg.svd(A, compute_uv=False)
    eps = np.finfo(np.float64).eps
    smax = float(s[0])
    tol = max(m, n) * eps * smax
    rank = int(np.sum(s > tol))
    duda = bool(np.any((s >= tol / 10.0) & (s <= 10.0 * tol)))
    t1 = time.perf_counter()
    despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    out = {
        "metodo": "a",
        "caso": data["id"],
        "rango": rank,
        "duda": duda,
        "tol": tol,
        "smax": smax,
        "tiempo_s": t1 - t0,
        "maxrss_antes": antes,
        "maxrss_despues": despues,
    }
    if con_svals:
        out["svals"] = [float(x) for x in s]
    return out


def ejecutar_b(data):
    if data["tipo"] == "int":
        from exacto.perfil_raices_realizabilidad import snf_diag
        M = data["M"]
        antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        t0 = time.perf_counter()
        diag = snf_diag(M)
        rank = len(diag)
        t1 = time.perf_counter()
        despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return {
            "metodo": "b",
            "caso": data["id"],
            "rango": rank,
            "tiempo_s": t1 - t0,
            "maxrss_antes": antes,
            "maxrss_despues": despues,
        }
    from exacto.perfil_truncacion_4d_snf_global import snf_global_auto
    filas = _filas_desde_json(data)
    antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    comp, _etapas = snf_global_auto(filas)
    rank = len(comp)
    t1 = time.perf_counter()
    despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {
        "metodo": "b",
        "caso": data["id"],
        "rango": rank,
        "tiempo_s": t1 - t0,
        "maxrss_antes": antes,
        "maxrss_despues": despues,
    }


def ejecutar_c(data):
    minmn = min(data["m"], data["n"])
    if data["tipo"] == "int":
        from exacto.modular import rango_mod_p
        from exacto.perfil_familias_invariantes import rho_mod_pk
        from exacto.perfil_raices_realizabilidad import snf_diag
        M = data["M"]
        antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        t0 = time.perf_counter()
        rank = None
        estado = None
        intentos = 0
        for p in (11, 2, 3):
            r1 = rango_mod_p(M, p)
            intentos += 1
            if r1 == minmn:
                rank = r1
                estado = "CERT_MOD_P"
                break
            r2 = rho_mod_pk(M, p, 2)
            intentos += 1
            if r2 == minmn:
                rank = r2
                estado = "CERT_PADIC"
                break
        if rank is None:
            rank = len(snf_diag(M))
            estado = "FALLBACK_SNF"
        t1 = time.perf_counter()
        despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return {
            "metodo": "c",
            "caso": data["id"],
            "rango": rank,
            "estado": estado,
            "intentos": intentos,
            "tiempo_s": t1 - t0,
            "maxrss_antes": antes,
            "maxrss_despues": despues,
        }
    from exacto.modular import rango_phi_modular, rango_phi_raiz
    from exacto.perfil_truncacion_4d_snf_global import snf_global_auto
    filas = _filas_desde_json(data)
    antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    rank = None
    estado = None
    intentos = 0
    for p in (11, 2, 3):
        if p == 11:
            r = rango_phi_raiz(filas, 11, 4)
            intentos += 1
            r_otra = rango_phi_raiz(filas, 11, 8)
            intentos += 1
            if r_otra > r:
                r = r_otra
        else:
            r = rango_phi_modular(filas, p)
            intentos += 1
        if r == minmn:
            rank = r
            estado = "CERT_MOD_P"
            break
    if rank is None:
        comp, _etapas = snf_global_auto(filas)
        rank = len(comp)
        estado = "FALLBACK_SNF"
    t1 = time.perf_counter()
    despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {
        "metodo": "c",
        "caso": data["id"],
        "rango": rank,
        "estado": estado,
        "intentos": intentos,
        "tiempo_s": t1 - t0,
        "maxrss_antes": antes,
        "maxrss_despues": despues,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metodo", required=True, choices=("a", "b", "c"))
    ap.add_argument("--cache", required=True)
    ap.add_argument("--con-svals", action="store_true")
    args = ap.parse_args()
    data = _cargar(args.cache)
    if args.metodo == "a":
        out = ejecutar_a(data, args.con_svals)
    elif args.metodo == "b":
        out = ejecutar_b(data)
    else:
        out = ejecutar_c(data)
    sys.stdout.write(json.dumps(out, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()

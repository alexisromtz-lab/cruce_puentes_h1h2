#!/usr/bin/env python3
"""Trabajador aislado del benchmark H1+H2.

Recibe un caso desde la cache temporal (sin ground truth) y ejecuta el
metodo pedido: (a) SVD float64, (b) SNF exacta completa, (c) pipeline
modular con fallback. Devuelve por stdout un unico objeto JSON con el
rango, estado, tiempo, memoria pico (RUSAGE_SELF) y, para (b) y (c), el
pico de memoria Python incremental de una segunda llamada no cronometrada
con tracemalloc. Este archivo es capa empirica: puede usar time, resource,
tracemalloc, numpy y float64 solo aqui.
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


def _medir_traza(func):
    """Ejecuta func con tracemalloc y devuelve (resultado, pico_bytes)."""
    import tracemalloc
    tracemalloc.start()
    try:
        res = func()
        _actual, pico = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return res, pico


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

        def correr():
            return len(snf_diag(M))
    else:
        from exacto.perfil_truncacion_4d_snf_global import snf_global_auto
        filas = _filas_desde_json(data)

        def correr():
            comp, _etapas = snf_global_auto(filas)
            return len(comp)
    antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    rank = correr()
    t1 = time.perf_counter()
    despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rank2, pico = _medir_traza(correr)
    assert rank2 == rank
    return {
        "metodo": "b",
        "caso": data["id"],
        "rango": rank,
        "tiempo_s": t1 - t0,
        "maxrss_antes": antes,
        "maxrss_despues": despues,
        "memoria_traza_pico_bytes": pico,
    }


def ejecutar_c(data):
    minmn = min(data["m"], data["n"])
    if data["tipo"] == "int":
        from exacto.fallback_exacto import rango_bareiss
        from exacto.modular import rango_mod_p, rho_mod_p2
        M = data["M"]

        def correr():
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
                if r1 > minmn // 2:
                    break
                r2 = rho_mod_p2(M, p)
                intentos += 1
                if r2 == minmn:
                    rank = r2
                    estado = "CERT_PADIC"
                    break
            if rank is None:
                rank = rango_bareiss(M)
                estado = "FALLBACK_EXACTO"
            return rank, estado, intentos, None
    else:
        from exacto.fallback_exacto import rango_phi_exacto
        from exacto.modular import (
            RAICES_P2_11,
            rango_phi_modular,
            rango_phi_raiz,
            rho_phi_p2_inert,
            rho_phi_p2_raiz,
        )
        filas = _filas_desde_json(data)
        m = data["m"]
        n = data["n"]

        def correr():
            rank = None
            estado = None
            intentos = 0
            rho2_por_primo = {}
            for p in (11, 2, 3):
                if p == 11:
                    r_mod = rango_phi_raiz(filas, 11, 4)
                    intentos += 1
                    r_otra = rango_phi_raiz(filas, 11, 8)
                    intentos += 1
                    if r_otra > r_mod:
                        r_mod = r_otra
                else:
                    r_mod = rango_phi_modular(filas, p)
                    intentos += 1
                if r_mod == minmn:
                    rank = r_mod
                    estado = "CERT_MOD_P"
                    break
                if r_mod > minmn // 2:
                    break
                if p == 11:
                    r1 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[0])
                    intentos += 1
                    r2 = rho_phi_p2_raiz(filas, 11, RAICES_P2_11[1])
                    intentos += 1
                    r_pad = r1 if r1 >= r2 else r2
                else:
                    r_pad = rho_phi_p2_inert(filas, p)
                    intentos += 1
                rho2_por_primo[str(p)] = r_pad
                if r_pad == minmn:
                    rank = r_pad
                    estado = "CERT_PADIC"
                    break
            if rank is None:
                rank = rango_phi_exacto(filas, m, n)
                estado = "FALLBACK_EXACTO"
            return rank, estado, intentos, rho2_por_primo

    antes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t0 = time.perf_counter()
    rank, estado, intentos, rho2 = correr()
    t1 = time.perf_counter()
    despues = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    res2, pico = _medir_traza(correr)
    assert (res2[0], res2[1], res2[2]) == (rank, estado, intentos)
    out = {
        "metodo": "c",
        "caso": data["id"],
        "rango": rank,
        "estado": estado,
        "intentos": intentos,
        "tiempo_s": t1 - t0,
        "maxrss_antes": antes,
        "maxrss_despues": despues,
        "memoria_traza_pico_bytes": pico,
    }
    if data["tipo"] == "phi":
        out["rho2_phi_por_primo"] = rho2
    return out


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

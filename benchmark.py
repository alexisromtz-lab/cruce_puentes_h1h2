#!/usr/bin/env python3
"""Arnés empírico del benchmark H1+H2 (capa empírica, no certificado).

Puede usar reloj (time.perf_counter), float64, numpy, resource y tracemalloc,
solo en esta capa y en metodo_worker.py. Lee el ground truth exacto
certificado de resultados/ground_truth.json, prepara una caché temporal
externa (fuera de los artefactos), ejecuta 5 repeticiones por (caso, método)
en subprocesos aislados con PYTHONDONTWRITEBYTECODE=1 python3 -B, agrega
medianas, hace el barrido uniforme de tolerancia y aplica la regla Go/No-go
G1-G6 (esquema h1h2-benchmark-v3, con G4 medida por tracemalloc en una
segunda llamada no cronometrada y G6 comparando t_c <= t_b caso por caso
en los 5 fallbacks de rango deficiente). Escribe resultados/benchmark.json
sin rutas locales ni timestamps.
"""

import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile

from exacto.bancos import construir_banco

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "resultados")
GT_PATH = os.path.join(RES, "ground_truth.json")
SALIDA = os.path.join(RES, "benchmark.json")
WORKER = os.path.join(AQUI, "metodo_worker.py")
PY = sys.executable
REPS = 5

# Rejilla de factores de tolerancia (etiqueta, valor float exacto de 10^k).
F_GRID = [
    ("1e-6", 1e-6),
    ("1e-4", 1e-4),
    ("1e-2", 1e-2),
    ("1", 1.0),
    ("1e2", 1e2),
    ("1e4", 1e4),
    ("1e6", 1e6),
]

MIB = 1048576.0
F_DEFICIENTES = (
    "rig_16",
    "rig_24",
    "rig_600_base",
    "rig_600_trunc",
    "z12_half",
)


def _cargar_json(ruta):
    with open(ruta, "r", encoding="utf-8") as f:
        return json.load(f)


def _preparar_cache(banco, dir_cache):
    """Escribe un JSON por caso con la matriz que recibe el trabajador."""
    rutas = {}
    for caso in banco:
        cid = caso["id"]
        if caso["tipo"] == "int":
            data = {
                "id": cid,
                "tipo": "int",
                "m": caso["m"],
                "n": caso["n"],
                "M": caso["M"],
            }
            if "M_racional" in caso:
                data["M_racional"] = caso["M_racional"]
        else:
            assert caso["tipo"] == "phi"
            filas_json = []
            for row in caso["filas"]:
                filas_json.append([[c, int(v[0]), int(v[1])]
                                   for c, v in row.items()])
            data = {
                "id": cid,
                "tipo": "phi",
                "m": caso["m"],
                "n": caso["n"],
                "filas": filas_json,
            }
        ruta = os.path.join(dir_cache, cid + ".json")
        with open(ruta, "w", encoding="utf-8") as f:
            json.dump(data, f, separators=(",", ":"), sort_keys=True)
        rutas[cid] = ruta
    return rutas


def _bytes_entrada_json(caso):
    if caso["tipo"] == "int":
        txt = json.dumps(caso["M"], separators=(",", ":"))
        return len(txt.encode("utf-8"))
    filas_json = []
    for row in caso["filas"]:
        filas_json.append([[c, int(v[0]), int(v[1])]
                           for c, v in row.items()])
    txt = json.dumps(filas_json, separators=(",", ":"))
    return len(txt.encode("utf-8"))


def _lanzar_worker(metodo, ruta_cache, con_svals=False):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [PY, "-B", WORKER, "--metodo", metodo, "--cache", ruta_cache]
    if con_svals:
        cmd.append("--con-svals")
    p = subprocess.run(cmd, cwd=AQUI, env=env, capture_output=True,
                       text=True, check=False)
    if p.returncode != 0:
        raise RuntimeError(
            "worker falló metodo=%s rc=%d stderr=%s"
            % (metodo, p.returncode, p.stderr.strip()[:500]))
    if p.stderr.strip():
        raise RuntimeError("worker stderr no vacío metodo=%s: %s"
                           % (metodo, p.stderr.strip()[:500]))
    lineas = [l for l in p.stdout.splitlines() if l.strip()]
    if len(lineas) != 1:
        raise RuntimeError("worker stdout debe tener 1 línea JSON (metodo=%s): %r"
                           % (metodo, p.stdout[:500]))
    return json.loads(lineas[0])


def _mediana(xs):
    return statistics.median(xs)


def _correr_caso(caso, ruta_cache, gt):
    cid = caso["id"]
    minmn = min(caso["m"], caso["n"])
    entrada = {
        "id": cid,
        "grupo": caso["grupo"],
        "tipo": caso["tipo"],
        "m": caso["m"],
        "n": caso["n"],
        "en_L": minmn >= 12,
        "bytes_entrada_json": _bytes_entrada_json(caso),
        "trabajo_cubico": caso["m"] * caso["n"] * minmn,
        "rango_exacto": gt[cid],
        "metodos": {},
    }
    reps_por_metodo = {"a": [], "b": [], "c": []}
    # Orden fijo por caso: a, b, c; dentro de cada método, 5 repeticiones.
    for metodo in ("a", "b", "c"):
        for _rep in range(REPS):
            out = _lanzar_worker(metodo, ruta_cache,
                                 con_svals=(metodo == "a"))
            if out["caso"] != cid or out["metodo"] != metodo:
                raise RuntimeError("respuesta de worker no coincide: %r" % (out,))
            reps_por_metodo[metodo].append(out)

    # Método (a): SVD float64
    reps_a = reps_por_metodo["a"]
    tiempos_a = [r["tiempo_s"] for r in reps_a]
    deltas_a = [max(0, r["maxrss_despues"] - r["maxrss_antes"]) / MIB
                for r in reps_a]
    picos_a = [r["maxrss_despues"] / MIB for r in reps_a]
    rangos_a = [r["rango"] for r in reps_a]
    dudas_a = [bool(r["duda"]) for r in reps_a]
    rango_a = int(_mediana(rangos_a))
    duda_a = any(dudas_a)
    svals = reps_a[0]["svals"]
    tol = reps_a[0]["tol"]
    smax = reps_a[0]["smax"]
    entrada["metodos"]["a"] = {
        "rango": rango_a,
        "error": rango_a != gt[cid],
        "duda": duda_a,
        "rango_reps": rangos_a,
        "duda_reps": dudas_a,
        "tiempo_mediano_s": _mediana(tiempos_a),
        "tiempo_reps_s": tiempos_a,
        "memoria_pico_mediana_MiB": _mediana(picos_a),
        "memoria_delta_mediana_MiB": _mediana(deltas_a),
        "memoria_delta_reps_MiB": deltas_a,
        "tol": tol,
        "smax": smax,
        "svals": svals,
    }

    # Método (b): SNF exacta completa
    reps_b = reps_por_metodo["b"]
    tiempos_b = [r["tiempo_s"] for r in reps_b]
    deltas_b = [max(0, r["maxrss_despues"] - r["maxrss_antes"]) / MIB
                for r in reps_b]
    picos_b = [r["maxrss_despues"] / MIB for r in reps_b]
    trazas_b = [r["memoria_traza_pico_bytes"] for r in reps_b]
    rangos_b = [r["rango"] for r in reps_b]
    rango_b = int(_mediana(rangos_b))
    mb = {
        "rango": rango_b,
        "error": rango_b != gt[cid],
        "rango_reps": rangos_b,
        "tiempo_mediano_s": _mediana(tiempos_b),
        "tiempo_reps_s": tiempos_b,
        "memoria_pico_mediana_MiB": _mediana(picos_b),
        "memoria_delta_mediana_MiB": _mediana(deltas_b),
        "memoria_delta_reps_MiB": deltas_b,
        "memoria_traza_pico_mediana_bytes": _mediana(trazas_b),
        "memoria_traza_pico_reps_bytes": trazas_b,
    }
    if caso["tipo"] == "phi":
        mb["nota"] = "snf_global_auto sobre Z[phi]"
    else:
        mb["nota"] = "snf_diag sobre Z"
    entrada["metodos"]["b"] = mb

    # Método (c): pipeline modular con fallback
    reps_c = reps_por_metodo["c"]
    tiempos_c = [r["tiempo_s"] for r in reps_c]
    deltas_c = [max(0, r["maxrss_despues"] - r["maxrss_antes"]) / MIB
                for r in reps_c]
    picos_c = [r["maxrss_despues"] / MIB for r in reps_c]
    trazas_c = [r["memoria_traza_pico_bytes"] for r in reps_c]
    rangos_c = [r["rango"] for r in reps_c]
    estados_c = [r["estado"] for r in reps_c]
    intentos_c = [r["intentos"] for r in reps_c]
    rango_c = int(_mediana(rangos_c))
    mc = {
        "rango": rango_c,
        "error": rango_c != gt[cid],
        "rango_reps": rangos_c,
        "estado": estados_c[0],
        "estados_reps": estados_c,
        "intentos": intentos_c[0],
        "intentos_reps": intentos_c,
        "tiempo_mediano_s": _mediana(tiempos_c),
        "tiempo_reps_s": tiempos_c,
        "memoria_pico_mediana_MiB": _mediana(picos_c),
        "memoria_delta_mediana_MiB": _mediana(deltas_c),
        "memoria_delta_reps_MiB": deltas_c,
        "memoria_traza_pico_mediana_bytes": _mediana(trazas_c),
        "memoria_traza_pico_reps_bytes": trazas_c,
    }
    if caso["tipo"] == "phi":
        rho2_reps = [r.get("rho2_phi_por_primo") for r in reps_c]
        assert all(x == rho2_reps[0] for x in rho2_reps)
        mc["rho2_phi_por_primo"] = rho2_reps[0]
    entrada["metodos"]["c"] = mc
    return entrada


def _barrido_tolerancia(banco, resultados, gt):
    """Barrido uniforme (Enmienda 3): mismo f para los 29 casos."""
    por_f = {}
    por_caso = {c["id"]: {lbl: None for lbl, _ in F_GRID}
                for c in banco}
    for etiqueta, f in F_GRID:
        casos_f = {}
        todos_ok = True
        for caso in banco:
            cid = caso["id"]
            a = resultados[cid]["metodos"]["a"]
            tol = a["tol"]
            th = tol * f
            rango_f = sum(1 for x in a["svals"] if x > th)
            duda_f = any((th / 10.0) <= x <= (10.0 * th)
                         for x in a["svals"])
            ok = rango_f == gt[cid]
            casos_f[cid] = {
                "rango": rango_f,
                "error": not ok,
                "duda": bool(duda_f),
            }
            por_caso[cid][etiqueta] = {
                "rango": rango_f,
                "error": not ok,
                "duda": bool(duda_f),
            }
            if (not ok) or duda_f:
                todos_ok = False
        por_f[etiqueta] = {
            "f": f,
            "recuperador_global": bool(todos_ok),
            "casos_error": [cid for cid in casos_f
                            if casos_f[cid]["error"]],
            "casos_duda": [cid for cid in casos_f
                           if casos_f[cid]["duda"]],
            "casos": casos_f,
        }
    descriptivo_por_caso = {}
    for cid in por_caso:
        aciertan_rango = []
        aciertan_sin_duda = []
        for etiqueta, _f in F_GRID:
            d = por_caso[cid][etiqueta]
            if not d["error"]:
                aciertan_rango.append(etiqueta)
                if not d["duda"]:
                    aciertan_sin_duda.append(etiqueta)
        descriptivo_por_caso[cid] = {
            "f_rango_correcto": aciertan_rango,
            "f_rango_correcto_sin_duda": aciertan_sin_duda,
            "recuperado_por_algun_f": len(aciertan_rango) > 0,
            "detalle": por_caso[cid],
        }
    return {
        "rejilla": [lbl for lbl, _ in F_GRID],
        "por_f": por_f,
        "por_caso_descriptivo": descriptivo_por_caso,
        "resumen": {
            "f_recuperadores_globales": [lbl for lbl, _ in F_GRID
                                         if por_f[lbl]["recuperador_global"]],
            "ningun_f_recuperador_global": not any(
                por_f[lbl]["recuperador_global"] for lbl, _ in F_GRID),
        },
    }


def _evaluar_go_no_go(banco, resultados, barrido):
    ids = [c["id"] for c in banco]
    ids_L = [c["id"] for c in banco
             if min(c["m"], c["n"]) >= 12]
    assert len(ids) == 29 and len(ids_L) == 22

    errores_c = [cid for cid in ids
                 if resultados[cid]["metodos"]["c"]["error"]]
    g1 = len(errores_c) == 0

    candidatos_g2 = []
    for cid in ids:
        a = resultados[cid]["metodos"]["a"]
        c = resultados[cid]["metodos"]["c"]
        if (a["error"] or a["duda"]) and (not c["error"]):
            candidatos_g2.append(cid)
    f_rec_global = barrido["resumen"]["f_recuperadores_globales"]
    g2 = bool(candidatos_g2) and len(f_rec_global) == 0

    speedups = {}
    ratios_mem_rss = {}
    ratios_mem_traza = {}
    for cid in ids_L:
        tb = resultados[cid]["metodos"]["b"]["tiempo_mediano_s"]
        tc = resultados[cid]["metodos"]["c"]["tiempo_mediano_s"]
        speedups[cid] = tb / tc if tc > 0 else float("inf")
        db = resultados[cid]["metodos"]["b"]["memoria_delta_mediana_MiB"]
        dc = resultados[cid]["metodos"]["c"]["memoria_delta_mediana_MiB"]
        ratios_mem_rss[cid] = dc / max(db, 1e-9)
        mb_t = resultados[cid]["metodos"]["b"][
            "memoria_traza_pico_mediana_bytes"]
        mc_t = resultados[cid]["metodos"]["c"][
            "memoria_traza_pico_mediana_bytes"]
        ratios_mem_traza[cid] = mc_t / max(mb_t, 1)
    median_speedup_L = _mediana([speedups[cid] for cid in ids_L])
    median_ratio_mem_traza_L = _mediana(
        [ratios_mem_traza[cid] for cid in ids_L])
    median_ratio_mem_rss_L = _mediana(
        [ratios_mem_rss[cid] for cid in ids_L])
    suma_t_b_L = sum(resultados[cid]["metodos"]["b"]["tiempo_mediano_s"]
                     for cid in ids_L)
    suma_t_c_L = sum(resultados[cid]["metodos"]["c"]["tiempo_mediano_s"]
                     for cid in ids_L)
    g3 = median_speedup_L >= 2.0
    g4 = median_ratio_mem_traza_L <= 1.25
    g5 = suma_t_c_L <= suma_t_b_L

    # G6 (v1.2.0): t_c <= t_b caso por caso en los 5 fallbacks de F.
    g6_por_caso = {}
    g6 = True
    for cid in F_DEFICIENTES:
        tb = resultados[cid]["metodos"]["b"]["tiempo_mediano_s"]
        tc = resultados[cid]["metodos"]["c"]["tiempo_mediano_s"]
        pasa_caso = bool(tc <= tb)
        g6 = g6 and pasa_caso
        g6_por_caso[cid] = {
            "t_b": tb,
            "t_c": tc,
            "b_sobre_c": tb / tc if tc > 0 else float("inf"),
            "pasa": pasa_caso,
        }

    veredicto = ("Go" if (g1 and g2 and g3 and g4 and g5 and g6)
                 else "No-go")
    fallback_ids = [cid for cid in ids
                    if resultados[cid]["metodos"]["c"]["estado"]
                    == "FALLBACK_EXACTO"]
    fallback_diag = {}
    for cid in fallback_ids:
        tb = resultados[cid]["metodos"]["b"]["tiempo_mediano_s"]
        tc = resultados[cid]["metodos"]["c"]["tiempo_mediano_s"]
        mb_t = resultados[cid]["metodos"]["b"][
            "memoria_traza_pico_mediana_bytes"]
        mc_t = resultados[cid]["metodos"]["c"][
            "memoria_traza_pico_mediana_bytes"]
        fallback_diag[cid] = {
            "estado": resultados[cid]["metodos"]["c"]["estado"],
            "intentos": resultados[cid]["metodos"]["c"]["intentos"],
            "t_b_s": tb,
            "t_c_s": tc,
            "speedup_b_sobre_c": tb / tc if tc > 0 else float("inf"),
            "b_sobre_c": tb / tc if tc > 0 else float("inf"),
            "ratio_traza_c_sobre_b": mc_t / max(mb_t, 1),
        }
    rho2_phi_diag = {}
    for cid in ids:
        if resultados[cid]["tipo"] == "phi":
            rho2_phi_diag[cid] = resultados[cid]["metodos"]["c"].get(
                "rho2_phi_por_primo")

    errores_a = [cid for cid in ids
                 if resultados[cid]["metodos"]["a"]["error"]]
    dudas_a = [cid for cid in ids
               if resultados[cid]["metodos"]["a"]["duda"]]
    estados_c = {}
    for cid in ids:
        e = resultados[cid]["metodos"]["c"]["estado"]
        estados_c[e] = estados_c.get(e, 0) + 1

    return {
        "G1": {
            "pasa": bool(g1),
            "errores_c": errores_c,
            "n_errores_c": len(errores_c),
        },
        "G2": {
            "pasa": bool(g2),
            "candidatos_a_falla_o_duda_y_c_ok": candidatos_g2,
            "f_recuperadores_globales": f_rec_global,
            "ningun_f_recuperador_global": len(f_rec_global) == 0,
        },
        "G3": {
            "pasa": bool(g3),
            "mediana_speedup_b_sobre_c_en_L": median_speedup_L,
            "umbral": 2.0,
        },
        "G4": {
            "pasa": bool(g4),
            "mediana_ratio_mem_traza_c_sobre_b_en_L":
                median_ratio_mem_traza_L,
            "umbral": 1.25,
            "diagnostico_ru_maxrss": {
                "mediana_ratio_mem_delta_c_sobre_b_en_L":
                    median_ratio_mem_rss_L,
                "nota": "diagnostico heredado; no decide G4 en v1.2.0",
            },
        },
        "G5": {
            "pasa": bool(g5),
            "suma_t_b_L_s": suma_t_b_L,
            "suma_t_c_L_s": suma_t_c_L,
        },
        "G6": {
            "pasa": bool(g6),
            "conjunto_F": list(F_DEFICIENTES),
            "por_caso": g6_por_caso,
            "nota": ("t_c <= t_b caso por caso en F (5/5); sin margen "
                     "ni clausula de escape, empate permitido"),
        },
        "veredicto": veredicto,
        "agregados": {
            "errores_a": errores_a,
            "n_errores_a": len(errores_a),
            "dudas_a": dudas_a,
            "n_dudas_a": len(dudas_a),
            "estados_c": estados_c,
            "speedup_b_sobre_c_por_caso_L": speedups,
            "ratio_mem_traza_c_sobre_b_por_caso_L": ratios_mem_traza,
            "ratio_mem_delta_ru_maxrss_c_sobre_b_por_caso_L":
                ratios_mem_rss,
        },
        "diagnosticos": {
            "fallback_exacto_por_caso": fallback_diag,
            "rho2_phi_por_primo": rho2_phi_diag,
        },
    }


def main():
    gt = _cargar_json(GT_PATH)
    banco = construir_banco()
    ids = [c["id"] for c in banco]
    assert set(ids) == set(gt.keys()), "ground truth no cubre el banco"
    dir_cache = tempfile.mkdtemp(prefix="h1h2_cache_")
    try:
        rutas = _preparar_cache(banco, dir_cache)
        resultados = {}
        for caso in banco:
            cid = caso["id"]
            resultados[cid] = _correr_caso(caso, rutas[cid], gt)
    finally:
        shutil.rmtree(dir_cache, ignore_errors=True)

    barrido = _barrido_tolerancia(banco, resultados, gt)
    go_no_go = _evaluar_go_no_go(banco, resultados, barrido)

    import numpy as np
    entorno = {
        "python": platform.python_version(),
        "implementacion": platform.python_implementation(),
        "numpy": np.__version__,
        "sistema": platform.system(),
        "release": platform.release(),
        "maquina": platform.machine(),
    }
    salida = {
        "esquema": "h1h2-benchmark-v3",
        "capa": "empirica (no certificado); registro exacto en certificado_exacto.txt",
        "nota_licencia": "GPL-3.0-or-later; ver LICENSE y NOTICE.md",
        "entorno": entorno,
        "repeticiones": REPS,
        "orden_casos": ids,
        "subconjunto_L": [c["id"] for c in banco
                          if min(c["m"], c["n"]) >= 12],
        "casos": resultados,
        "barrido_tolerancia": barrido,
        "go_no_go": go_no_go,
    }
    with open(SALIDA, "w", encoding="utf-8") as f:
        json.dump(salida, f, sort_keys=True, indent=2, ensure_ascii=False)
        f.write("\n")

    print("benchmark H1+H2 completado: %d casos, %d repeticiones"
          % (len(banco), REPS))
    print("G1=%s G2=%s G3=%s G4=%s G5=%s G6=%s veredicto=%s"
          % (go_no_go["G1"]["pasa"], go_no_go["G2"]["pasa"],
             go_no_go["G3"]["pasa"], go_no_go["G4"]["pasa"],
             go_no_go["G5"]["pasa"], go_no_go["G6"]["pasa"],
             go_no_go["veredicto"]))
    for cid in F_DEFICIENTES:
        d = go_no_go["G6"]["por_caso"][cid]
        print("G6 %s: t_b=%.6f t_c=%.6f b/c=%.4f pasa=%s"
              % (cid, d["t_b"], d["t_c"], d["b_sobre_c"], d["pasa"]))
    print("mediana speedup L=%.4f ratio_mem_traza_L=%.4f ratio_mem_rss_L=%.4f"
          % (go_no_go["G3"]["mediana_speedup_b_sobre_c_en_L"],
             go_no_go["G4"]["mediana_ratio_mem_traza_c_sobre_b_en_L"],
             go_no_go["G4"]["diagnostico_ru_maxrss"][
                 "mediana_ratio_mem_delta_c_sobre_b_en_L"]))
    print("TODO OK: benchmark.py")


if __name__ == "__main__":
    main()

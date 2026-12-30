#!/usr/bin/env python3
"""verificar.py — autoverificacion determinista del paquete H1+H2.

Solo int / fractions.Fraction; cero float, cero reloj, cero red, cero
aleatoriedad. Verifica:

1. El certificado exacto (resultados/certificado_exacto.txt y ground_truth).
2. Que el metodo (c) de rango_exacto.py reproduce los 29 rangos certificados
   y los estados esperados (24 modulares, 5 fallback exacto).
3. Casos sinteticos de los tipos de certificado (incluidos CERT_PADIC y
   padic_p2_phi) y rechazo de entradas invalidas (floats, booleanos,
   matrices no rectangulares).
4. La consistencia interna de resultados/benchmark.json (esquema v3) y la
   regla Go/No-go G1-G6 recalculada con aritmetica exacta (mediana y sumas
   con Fraction; G4 sobre memoria_traza_pico_mediana_bytes; G6 con
   Fraction sobre los tiempos medianos publicados de F, empate permitido).
5. Ausencia de rutas locales y de marcas temporales variables en artefactos.
6. El manifiesto SHA256SUMS.txt contra todos los archivos del repositorio.

Escribe solo por stdout; termina con TODO OK: verificar.py si todo pasa.
"""

import hashlib
import json
import os
import re
from fractions import Fraction

from exacto.bancos import construir_banco
from rango_exacto import cargar_json_estricto, certificar_entrada
from validar_v11 import (
    SEMILLA,
    Azar,
    validar_bareiss,
    validar_phi_exacto,
    validar_rho_mod_p2,
    validar_rho_phi_p2,
)

AQUI = os.path.dirname(os.path.abspath(__file__))
REJILLA_F = ("1e-6", "1e-4", "1e-2", "1", "1e2", "1e4", "1e6")
FALLBACK_ESPERADOS = {
    "rig_16", "rig_24", "rig_600_base", "rig_600_trunc", "z12_half",
}
F_DEFICIENTES = (
    "rig_16", "rig_24", "rig_600_base", "rig_600_trunc", "z12_half",
)
CANDIDATOS_G2_ESPERADOS = {
    "z12_k4", "z12_k6", "z12_k8", "z12_k10", "z12_k12",
}


def _prohibir_float(texto):
    raise AssertionError("float inesperado en JSON: %s" % texto)


def _prohibir_constante(texto):
    raise AssertionError("constante inesperada en JSON: %s" % texto)


def _leer(rel):
    with open(os.path.join(AQUI, rel), "r", encoding="utf-8") as f:
        return f.read()


def _cargar_json(rel, exacto=False):
    texto = _leer(rel)
    if exacto:
        return json.loads(texto, parse_float=Fraction,
                          parse_constant=_prohibir_constante)
    return json.loads(texto, parse_float=_prohibir_float,
                      parse_constant=_prohibir_constante)


def _mediana(xs):
    ys = sorted(xs)
    n = len(ys)
    if n == 0:
        raise AssertionError("mediana de lista vacia")
    if n % 2:
        return ys[n // 2]
    return (ys[n // 2 - 1] + ys[n // 2]) / 2


def _payload_json(caso):
    cid = caso["id"]
    if caso["tipo"] == "int":
        return json.dumps({
            "id": cid, "tipo": "int", "m": caso["m"], "n": caso["n"],
            "M": caso["M"],
        }, separators=(",", ":"), sort_keys=True)
    filas = []
    for row in caso["filas"]:
        filas.append([[c, int(v[0]), int(v[1])]
                      for c, v in sorted(row.items())])
    return json.dumps({
        "id": cid, "tipo": "phi", "m": caso["m"], "n": caso["n"],
        "filas": filas,
    }, separators=(",", ":"), sort_keys=True)


def _verificar_metodo_c(banco, gt, lineas):
    estados = {}
    for caso in banco:
        cid = caso["id"]
        texto = _payload_json(caso)
        obj = cargar_json_estricto(texto)
        res = certificar_entrada(obj)
        assert res["id"] == cid, cid
        assert res["m"] == caso["m"] and res["n"] == caso["n"], cid
        assert res["rango"] == gt[cid], (cid, res["rango"], gt[cid])
        assert res["rango_pleno"] == (res["rango"] == min(res["m"], res["n"]))
        cert = res["certificado"]
        estados[cert] = estados.get(cert, 0) + 1
        es_fallback = cert in ("exacto", "exacto_phi")
        assert es_fallback == (cid in FALLBACK_ESPERADOS), (cid, cert)
        if cid in FALLBACK_ESPERADOS:
            esperado = "exacto_phi" if caso["tipo"] == "phi" else "exacto"
            assert cert == esperado, (cid, cert, esperado)
    assert estados == {"mod_p": 24, "exacto": 3, "exacto_phi": 2}, estados
    lineas.append("metodo_c: 29/29 rangos exactos; estados=%s" % (
        ", ".join("%s=%d" % (k, estados[k]) for k in sorted(estados))))


def _verificar_sinteticos(lineas):
    # Matriz entera rango pleno: certificado mod 11 en 1 intento.
    r = certificar_entrada(cargar_json_estricto(
        "[[1,0,0],[0,2,0],[0,0,3]]"))
    assert r["rango"] == 3 and r["certificado"] == "mod_p"
    assert r["primo"] == 11 and r["intentos"] == 1 and r["rango_pleno"]

    # Rango pleno con factores 2, 3, 11 de valoracion 1: cae a Z/11^2.
    r = certificar_entrada(cargar_json_estricto("[[66,0],[0,1]]"))
    assert r["rango"] == 2 and r["certificado"] == "padic_p2"
    assert r["primo"] == 11 and r["intentos"] == 2

    # Rango deficiente: fallback exacto por Bareiss (6 intentos).
    r = certificar_entrada(cargar_json_estricto("[[1,2],[2,4]]"))
    assert r["rango"] == 1 and r["certificado"] == "exacto"
    assert r["intentos"] == 6 and not r["rango_pleno"]

    # Matriz nula y matriz sin columnas.
    r = certificar_entrada(cargar_json_estricto("[[0,0],[0,0]]"))
    assert r["rango"] == 0 and r["certificado"] == "exacto"
    r = certificar_entrada(cargar_json_estricto("[[],[]]"))
    assert r["rango"] == 0 and r["certificado"] == "trivial"

    # Z[phi]: rango pleno certificado por F_11[phi] (dos raices).
    phi_plena = ('{"tipo":"phi","n":2,'
                 '"filas":[[[0,1,0]],[[1,1,0]]]}')
    r = certificar_entrada(cargar_json_estricto(phi_plena))
    assert r["rango"] == 2 and r["certificado"] == "mod_p_phi"
    assert r["primo"] == 11 and r["raices"] == [4, 8]
    assert r["intentos"] == 2 and r["rango_pleno"]

    # Z[phi]: filas iguales -> fallback exacto en Z[phi] (k=1 y k=2).
    phi_sing = ('{"tipo":"phi","n":2,'
                '"filas":[[[0,1,0]],[[0,1,0]]]}')
    r = certificar_entrada(cargar_json_estricto(phi_sing))
    assert r["rango"] == 1 and r["certificado"] == "exacto_phi"
    assert r["intentos"] == 8 and not r["rango_pleno"]

    # Z[phi] con un primo ajeno a 2 y pi: rango exacto 1.
    phi_primo_3 = ('{"tipo":"phi","n":2,'
                   '"filas":[[[0,3,0]],[]]}')
    r = certificar_entrada(cargar_json_estricto(phi_primo_3))
    assert r["rango"] == 1 and r["certificado"] == "exacto_phi"
    assert r["intentos"] == 8 and not r["rango_pleno"]

    # Z[phi]: rango pleno certificado por refinamiento p=11 k=2
    # (raices levantadas 37 y 85 modulo 121; fases mod 11 y k=1 previas).
    phi_p2_11 = ('{"tipo":"phi","n":2,'
                 '"filas":[[[0,11,0]],[[1,1,0]]]}')
    r = certificar_entrada(cargar_json_estricto(phi_p2_11))
    assert r["rango"] == 2 and r["certificado"] == "padic_p2_phi"
    assert r["primo"] == 11 and r["raices"] == [37, 85]
    assert r["intentos"] == 4 and r["rango_pleno"]

    # Z[phi]: rango pleno certificado por refinamiento inerte p=2 k=2.
    phi_p2_2 = ('{"tipo":"phi","n":2,'
                '"filas":[[[0,242,0]],[[1,1,0]]]}')
    r = certificar_entrada(cargar_json_estricto(phi_p2_2))
    assert r["rango"] == 2 and r["certificado"] == "padic_p2_phi"
    assert r["primo"] == 2 and r["raices"] is None
    assert r["intentos"] == 6 and r["rango_pleno"]

    # Entradas invalidas rechazadas de forma determinista.
    invalidos = [
        "[[1.0]]",
        "[[true]]",
        "[[1],[1,2]]",
        '{"tipo":"phi","n":1,"filas":[[[1,2,3]]]}',
        '{"tipo":"phi","n":2,"filas":[[[0,1,0],[0,2,0]]]}',
        '{"tipo":"int","M":[[1]],"n":2}',
    ]
    for txt in invalidos:
        try:
            obj = cargar_json_estricto(txt)
            certificar_entrada(obj)
        except ValueError:
            continue
        raise AssertionError("entrada invalida aceptada: %s" % txt)
    lineas.append("sinteticos: 10 certificados OK; 6 entradas invalidas rechazadas")


def _verificar_artefactos(gt):
    texto_cert = _leer("resultados/certificado_exacto.txt")
    assert texto_cert.splitlines()[-1] == "TODO OK: certificado_exacto.py"
    assert "casos=29 L(min_dim>=12)=22" in texto_cert

    gt_fichero = _cargar_json("resultados/ground_truth.json")
    assert gt_fichero == gt
    assert len(gt) == 29

    for rel in ("README.md", "NOTICE.md", "PREREGISTRO_H1_H2.md",
                "PREREGISTRO_v1.1.0.md", "PREREGISTRO_v1.2.0.md",
                "RESULTADO_H1_H2.md",
                "H0_ESQUELETO.md", "H0_REGISTRO.md",
                ".zenodo.json", "CITATION.cff", "PUBLICACION_v1.0.0.md",
                "PUBLICACION_v1.1.0.md", "PUBLICACION_v1.2.0.md",
                "validar_v12.py",
                "resultados/benchmark.json",
                "resultados/certificado_exacto.txt",
                "resultados/ground_truth.json"):
        txt = _leer(rel)
        for pat in ("/Users/", "/home/", "/private/", "/var/folders/",
                    "file://"):
            assert pat not in txt, (rel, pat)
        assert re.search(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}", txt) is None, rel


def _verificar_h0(lineas):
    reg = re.sub(r"\s+", " ", _leer("H0_REGISTRO.md"))
    for clave in (
        "B parcial",
        "no encontrado en las fuentes consultadas hasta el 2026-12-30",
        "10.5281/zenodo.25721713",
        "10.5281/zenodo.24841069",
        "10.5281/zenodo.22020928",
        "10.1016/j.jcta.2016.06.013",
        "10.1016/j.jctb.2008.02.002",
        "10.13001/1081-3810.1118",
        "10.1145/1576702.1576748",
        "10.1016/0024-3795(93)90241-F",
        "10.13001/ela.2026.10075",
        "arXiv:2607.23506",
        "arXiv:1401.4567",
        "arXiv:1912.06156",
        "arXiv:2405.04330",
        "fmpz_mat_rank_certify_lu_mod_p",
        "rank(algorithm='modp')",
    ):
        assert clave in reg, clave
    esq = _leer("H0_ESQUELETO.md")
    assert "H0_REGISTRO.md" in esq
    for rel in ("README.md", "NOTICE.md", "RESULTADO_H1_H2.md"):
        assert "H0_REGISTRO.md" in _leer(rel), rel
    assert "B parcial" in _leer("README.md")
    assert "B parcial" in _leer("RESULTADO_H1_H2.md")
    lineas.append("H0: registro, decision B parcial e identificadores OK")


def _verificar_benchmark(banco, gt, lineas):
    bm = _cargar_json("resultados/benchmark.json", exacto=True)
    assert bm["esquema"] == "h1h2-benchmark-v3"
    assert bm["repeticiones"] == 5
    ids = [c["id"] for c in banco]
    assert bm["orden_casos"] == ids
    ids_L = [c["id"] for c in banco if min(c["m"], c["n"]) >= 12]
    assert bm["subconjunto_L"] == ids_L and len(ids_L) == 22
    casos = bm["casos"]
    assert set(casos.keys()) == set(ids)

    for cid in ids:
        c = casos[cid]
        assert c["rango_exacto"] == gt[cid], cid
        assert c["tipo"] == next(x["tipo"] for x in banco if x["id"] == cid)
        mb = c["metodos"]["b"]
        mc = c["metodos"]["c"]
        assert not mb["error"] and mb["rango"] == gt[cid], cid
        assert not mc["error"] and mc["rango"] == gt[cid], cid
        for metodo in ("b", "c"):
            mm = c["metodos"][metodo]
            trazas = mm["memoria_traza_pico_reps_bytes"]
            assert isinstance(trazas, list) and len(trazas) == 5, cid
            assert all(isinstance(x, int) and x >= 0 for x in trazas), cid
            med_t = _mediana([Fraction(x) for x in trazas])
            assert med_t.denominator == 1, cid
            assert mm["memoria_traza_pico_mediana_bytes"] == med_t, cid
            assert len(mm["tiempo_reps_s"]) == 5, cid
        assert mc["estado"] in ("CERT_MOD_P", "CERT_PADIC",
                                "FALLBACK_EXACTO"), cid
        assert len(mc["estados_reps"]) == 5, cid
        assert all(e == mc["estado"] for e in mc["estados_reps"]), cid
        assert len(mc["intentos_reps"]) == 5, cid
        assert all(k == mc["intentos"] for k in mc["intentos_reps"]), cid

    # G1: cero errores de (c).
    errores_c = [cid for cid in ids if casos[cid]["metodos"]["c"]["error"]]
    assert len(errores_c) == 0
    states = {}
    for cid in ids:
        e = casos[cid]["metodos"]["c"]["estado"]
        states[e] = states.get(e, 0) + 1
    assert states == {"CERT_MOD_P": 24, "FALLBACK_EXACTO": 5}, states
    fallbacks = {cid for cid in ids
                 if casos[cid]["metodos"]["c"]["estado"] == "FALLBACK_EXACTO"}
    assert fallbacks == FALLBACK_ESPERADOS

    # G2: existe caso con (a) falla/duda y (c) ok; ningun f global recupera.
    cand = []
    for cid in ids:
        ma = casos[cid]["metodos"]["a"]
        mc = casos[cid]["metodos"]["c"]
        if (ma["error"] or ma["duda"]) and not mc["error"]:
            cand.append(cid)
    assert set(cand) == CANDIDATOS_G2_ESPERADOS, cand
    bar = bm["barrido_tolerancia"]
    assert tuple(bar["rejilla"]) == REJILLA_F
    for lbl in REJILLA_F:
        pf = bar["por_f"][lbl]
        rec = (len(pf["casos_error"]) == 0 and len(pf["casos_duda"]) == 0)
        assert pf["recuperador_global"] == rec, lbl
        assert len(pf["casos"]) == 29
    assert bar["resumen"]["f_recuperadores_globales"] == []
    assert bar["resumen"]["ningun_f_recuperador_global"] is True
    assert len(bar["por_caso_descriptivo"]) == 29

    # G3, G4, G5, G6 recalculados con Fraction sobre los datos publicados.
    speedups = []
    ratios = []
    ratios_rss = []
    for cid in ids_L:
        t_b = casos[cid]["metodos"]["b"]["tiempo_mediano_s"]
        t_c = casos[cid]["metodos"]["c"]["tiempo_mediano_s"]
        assert t_b > 0 and t_c > 0, cid
        speedups.append(t_b / t_c)
        mb_t = casos[cid]["metodos"]["b"][
            "memoria_traza_pico_mediana_bytes"]
        mc_t = casos[cid]["metodos"]["c"][
            "memoria_traza_pico_mediana_bytes"]
        assert isinstance(mb_t, int) and mb_t >= 0, cid
        assert isinstance(mc_t, int) and mc_t >= 0, cid
        den_t = mb_t if mb_t > 1 else 1
        ratios.append(Fraction(mc_t, den_t))
        d_b = casos[cid]["metodos"]["b"]["memoria_delta_mediana_MiB"]
        d_c = casos[cid]["metodos"]["c"]["memoria_delta_mediana_MiB"]
        den = d_b if d_b > Fraction(1, 10 ** 9) else Fraction(1, 10 ** 9)
        ratios_rss.append(d_c / den)
    med_speedup = _mediana(speedups)
    med_ratio = _mediana(ratios)
    med_ratio_rss = _mediana(ratios_rss)
    sum_b = sum(casos[cid]["metodos"]["b"]["tiempo_mediano_s"]
                for cid in ids_L)
    sum_c = sum(casos[cid]["metodos"]["c"]["tiempo_mediano_s"]
                for cid in ids_L)
    assert med_speedup >= 2, med_speedup
    assert med_ratio <= Fraction(5, 4), med_ratio
    assert sum_c <= sum_b

    g = bm["go_no_go"]
    for clave in ("G1", "G2", "G3", "G4", "G5"):
        assert g[clave]["pasa"] is True, clave
    assert g["G1"]["n_errores_c"] == 0
    assert g["G2"]["candidatos_a_falla_o_duda_y_c_ok"] == cand
    assert g["G2"]["f_recuperadores_globales"] == []

    # G6 (v1.2.0): t_c <= t_b caso por caso en F, recalculado con Fraction.
    g6 = g["G6"]
    assert g6["conjunto_F"] == list(F_DEFICIENTES)
    assert set(g6["por_caso"]) == set(F_DEFICIENTES)
    g6_ok = True
    for cid in F_DEFICIENTES:
        t_b = casos[cid]["metodos"]["b"]["tiempo_mediano_s"]
        t_c = casos[cid]["metodos"]["c"]["tiempo_mediano_s"]
        assert t_b > 0 and t_c > 0, cid
        d = g6["por_caso"][cid]
        assert isinstance(d["t_b"], (int, Fraction)), cid
        assert isinstance(d["t_c"], (int, Fraction)), cid
        tol_g6 = Fraction(1, 10 ** 9)
        assert abs(d["t_b"] - t_b) <= tol_g6, cid
        assert abs(d["t_c"] - t_c) <= tol_g6, cid
        assert d["pasa"] is (t_c <= t_b), cid
        assert abs(Fraction(d["b_sobre_c"]) - t_b / t_c) <= tol_g6, cid
        g6_ok = g6_ok and (t_c <= t_b)
    assert g6["pasa"] is g6_ok
    veredicto_esperado = "Go" if g6_ok else "No-go"
    assert g["veredicto"] == veredicto_esperado, (g["veredicto"],
                                                  veredicto_esperado)
    # Los agregados publicados se derivaron en la capa empirica con float;
    # se contrastan con el recalculo exacto con tolerancia racional 1e-9.
    tol = Fraction(1, 10 ** 9)
    assert abs(Fraction(g["G3"]["mediana_speedup_b_sobre_c_en_L"])
               - med_speedup) <= tol
    assert abs(Fraction(
        g["G4"]["mediana_ratio_mem_traza_c_sobre_b_en_L"])
        - med_ratio) <= tol
    assert abs(Fraction(
        g["G4"]["diagnostico_ru_maxrss"][
            "mediana_ratio_mem_delta_c_sobre_b_en_L"])
        - med_ratio_rss) <= tol
    assert abs(Fraction(g["G5"]["suma_t_b_L_s"]) - sum_b) <= tol
    assert abs(Fraction(g["G5"]["suma_t_c_L_s"]) - sum_c) <= tol

    # Diagnosticos obligatorios (no deciden el veredicto).
    diag = g["diagnosticos"]
    fb = diag["fallback_exacto_por_caso"]
    assert set(fb) == FALLBACK_ESPERADOS
    for cid in FALLBACK_ESPERADOS:
        mc = casos[cid]["metodos"]["c"]
        assert fb[cid]["estado"] == "FALLBACK_EXACTO", cid
        assert fb[cid]["intentos"] == mc["intentos"], cid
        t_b = casos[cid]["metodos"]["b"]["tiempo_mediano_s"]
        t_c = mc["tiempo_mediano_s"]
        assert abs(Fraction(fb[cid]["t_b_s"]) - t_b) <= tol, cid
        assert abs(Fraction(fb[cid]["t_c_s"]) - t_c) <= tol, cid
        for clave in ("speedup_b_sobre_c", "b_sobre_c"):
            assert abs(Fraction(fb[cid][clave]) - t_b / t_c) <= tol, cid
        mb_t = casos[cid]["metodos"]["b"][
            "memoria_traza_pico_mediana_bytes"]
        mc_t = mc["memoria_traza_pico_mediana_bytes"]
        den = mb_t if mb_t > 1 else 1
        ratio_traza = Fraction(mc_t, den)
        assert abs(Fraction(fb[cid]["ratio_traza_c_sobre_b"])
                   - ratio_traza) <= tol, cid
    rho2_diag = diag["rho2_phi_por_primo"]
    phi_ids = [cid for cid in ids if casos[cid]["tipo"] == "phi"]
    assert set(rho2_diag) == set(phi_ids)
    for cid in phi_ids:
        rho2_caso = casos[cid]["metodos"]["c"]["rho2_phi_por_primo"]
        assert rho2_diag[cid] == rho2_caso, cid
        assert isinstance(rho2_caso, dict), cid
        assert set(rho2_caso) <= {"11", "2", "3"}, cid
        assert all(isinstance(v, int) and v >= 0
                   for v in rho2_caso.values()), cid
    lineas.append("benchmark: G1..G5 OK; G6=%s; veredicto=%s; L=%d"
                  % (g["G6"]["pasa"], g["veredicto"], len(ids_L)))
    lineas.append("G3 mediana exacta speedup>=2 OK; G4 mediana ratio traza<=5/4 OK; "
                  "G5 suma t_c<=t_b OK; G6 t_c<=t_b en F recalculado exacto")


def _verificar_limpieza(lineas):
    sucios = []
    for base, dirs, files in os.walk(AQUI):
        if ".git" in dirs:
            dirs.remove(".git")
        for d in dirs:
            if d == "__pycache__":
                sucios.append(os.path.join(base, d))
        for fn in files:
            if fn.endswith(".pyc") or fn == ".DS_Store":
                sucios.append(os.path.join(base, fn))
    assert not sucios, sucios
    lineas.append("limpieza: 0 __pycache__, 0 *.pyc, 0 .DS_Store")


def _verificar_manifiesto(lineas):
    ruta = os.path.join(AQUI, "SHA256SUMS.txt")
    assert os.path.isfile(ruta), "falta SHA256SUMS.txt"
    with open(ruta, "r", encoding="utf-8") as f:
        lineas_m = f.read().splitlines()
    entradas = {}
    for ln in lineas_m:
        assert len(ln) > 66 and ln[64:66] == "  ", repr(ln[:80])
        h = ln[:64]
        rel = ln[66:]
        assert re.fullmatch(r"[0-9a-f]{64}", h), rel
        assert not rel.startswith("/") and ".." not in rel.split("/"), rel
        assert rel not in entradas, rel
        entradas[rel] = h
    actuales = set()
    for base, dirs, files in os.walk(AQUI):
        dirs[:] = sorted(d for d in dirs
                         if d not in (".git", "__pycache__"))
        for fn in files:
            if fn.endswith(".pyc") or fn == ".DS_Store":
                continue
            rel = os.path.relpath(os.path.join(base, fn), AQUI)
            rel = rel.replace(os.sep, "/")
            if rel == "SHA256SUMS.txt":
                continue
            actuales.add(rel)
    assert set(entradas) == actuales, (
        sorted(set(entradas) - actuales), sorted(actuales - set(entradas)))
    for rel in sorted(entradas):
        with open(os.path.join(AQUI, rel), "rb") as f:
            digest = hashlib.sha256(f.read()).hexdigest()
        assert digest == entradas[rel], rel
    lineas.append("manifiesto: %d archivos SHA256 OK" % len(entradas))


def main():
    lineas = []
    lineas.append("verificar.py — autoverificacion H1+H2")
    texto_gt = _leer("resultados/ground_truth.json")
    gt = json.loads(texto_gt, parse_float=_prohibir_float,
                    parse_constant=_prohibir_constante)
    banco = construir_banco()
    assert len(banco) == 29
    assert sum(1 for c in banco if min(c["m"], c["n"]) >= 12) == 22
    assert set(gt.keys()) == {c["id"] for c in banco}
    lineas.append("banco: 29 casos; L(min_dim>=12)=22")
    _verificar_artefactos(gt)
    lineas.append("artefactos: certificado exacto, ground_truth y sin rutas OK")
    _verificar_h0(lineas)
    _verificar_metodo_c(banco, gt, lineas)
    _verificar_sinteticos(lineas)
    azar = Azar(SEMILLA)
    a1, a2 = validar_bareiss(azar, banco)
    b1, b2 = validar_rho_mod_p2(azar, banco)
    c1, c2 = validar_rho_phi_p2(azar, banco)
    d1, d2 = validar_phi_exacto(azar, banco, gt)
    lineas.append(
        "validaciones v1.1.0: bareiss=%d+%d rho_p2=%d+%d "
        "rho_phi_p2=%d+%d phi_exacto=%d+%d OK"
        % (a1, a2, b1, b2, c1, c2, d1, d2))
    _verificar_benchmark(banco, gt, lineas)
    _verificar_limpieza(lineas)
    _verificar_manifiesto(lineas)
    lineas.append("TODO OK: verificar.py")
    print("\n".join(lineas))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Certificado exacto del banco H1+H2 (ground truth de rango/SNF).

Solo int / fractions.Fraction. Cero floats, cero reloj, cero random,
cero red, cero rutas absolutas en la salida. Escribe de forma determinista
resultados/certificado_exacto.txt.
"""

import json
import os

from exacto.bancos import construir_banco
from exacto.perfil_laplacianos_politopos import cadena
from exacto.perfil_raices_realizabilidad import snf_diag
from exacto.perfil_truncacion_4d_clase5 import rango_mod5
from exacto.perfil_truncacion_4d_snf_global import snf_global_auto

AQUI = os.path.dirname(os.path.abspath(__file__))
SALIDA = os.path.join(AQUI, "resultados", "certificado_exacto.txt")
SALIDA_GT = os.path.join(AQUI, "resultados", "ground_truth.json")

CADENAS_LAP = {
    "lap_5_L0_red": "1 | 5^3",
    "lap_5_L1": "5^10",
    "lap_5_L2": "5^10",
    "lap_5_L3_red": "1 | 5^3",
    "lap_16_L0_red": "1^3 | 3 | 12 | 48^2",
    "lap_16_L1": "1^12 | 12^6 | 96^6",
    "lap_16_L2": "1^16 | 2^4 | 24^8 | 192^4",
    "lap_16_L3_red": "1^8 | 2^2 | 8 | 24^3 | 96",
    "lap_8_L0_red": "1^8 | 2^2 | 8 | 24^3 | 96",
    "lap_8_L1": "1^16 | 2^4 | 24^8 | 192^4",
    "lap_8_L2": "1^12 | 12^6 | 96^6",
    "lap_8_L3_red": "1^3 | 3 | 12 | 48^2",
    "lap_24_L0_red": "1^10 | 2^2 | 4^3 | 80^6 | 320 | 960",
    "lap_24_L1": ("1^66 | 2^2 | 4^8 | 8^4 | 40 | 80^2 | 160^4 | 320"
                  " | 6400^6 | 76800 | 691200"),
    "lap_24_L2": ("1^66 | 2^2 | 4^8 | 8^4 | 40 | 80^2 | 160^4 | 320"
                  " | 6400^6 | 76800 | 691200"),
    "lap_24_L3_red": "1^10 | 2^2 | 4^3 | 80^6 | 320 | 960",
    "lap_600_L0_red": ("1^76 | 2^3 | 6^4 | 42 | 84^3 | 252^7 | 504^9"
                       " | 1008 | 5040^6 | 25200 | 151200^8"),
}

DIAG_RIG = {
    "rig_5": [1] * 10,
    "rig_16": [1] * 18 + [2, 2, 2, 4],
    "rig_8": [2] * 32,
    "rig_24": [1] * 23 + [2] * 51 + [4] * 10 + [8] * 2,
}

ESPERADO_PHI = {
    "rig_600_base": {"v2": [285, 181, 4, 0], "vpi": [469, 1]},
    "rig_600_trunc": {"v2": [308, 193, 5, 2], "vpi": [506, 2]},
}

RANGO_MOD5_PHI = {
    "rig_600_base": 469,
    "rig_600_trunc": 506,
}


def _es_cadena_valida(diag):
    if any(x <= 0 for x in diag):
        return False
    for i in range(len(diag) - 1):
        if diag[i + 1] % diag[i] != 0:
            return False
    return True


def _verificar_z12(caso, lineas):
    cid = caso["id"]
    M = caso["M"]
    k = caso["k"]
    from exacto.bancos import vector_h_12
    h = vector_h_12()
    diag = snf_diag(M)
    assert _es_cadena_valida(diag)
    if k == 0:
        # t = 1/2: M h = 0, rango exacto 11
        for i in range(12):
            s = 0
            for j in range(12):
                s += M[i][j] * h[j]
            assert s == 0
        assert len(diag) == 11
        assert all(x > 0 for x in diag)
        lineas.append("  z12_half: rank=11 cadena=%s kernel_h=0 OK"
                      % cadena(diag))
    else:
        assert len(diag) == 12
        # M h = 12 h (autovalor 12 simple)
        for i in range(12):
            s = 0
            for j in range(12):
                s += M[i][j] * h[j]
            assert s == 12 * h[i]
        # En el complemento ortogonal a h, M v = 12 D v. Base entera
        # v_j = h[0]*e_j - h[j]*e_0 (j=1..11), h^T v_j = 0.
        D = caso["D"]
        for j in range(1, 12):
            v = [0] * 12
            v[j] = h[0]
            v[0] = -h[j]
            hv = sum(h[t] * v[t] for t in range(12))
            assert hv == 0
            for i in range(12):
                s = 0
                for t in range(12):
                    s += M[i][t] * v[t]
                assert s == 12 * D * v[i]
        # det = producto de la diagonal SNF = 12^12 * D^11
        prod = 1
        for x in diag:
            prod *= x
        assert prod == (12 ** 12) * (D ** 11)
        lineas.append("  %s: rank=12 D=%d cadena=%s det=12^12*D^11 OK"
                      % (cid, D, cadena(diag)))
    return len(diag)


def _verificar_phi(caso, lineas):
    cid = caso["id"]
    filas = caso["filas"]
    comp, _etapas = snf_global_auto(filas)
    rank = len(comp)
    v2 = [0, 0, 0, 0]
    vpi = [0, 0]
    for a, b in comp:
        assert 0 <= a < 4 and 0 <= b < 2, (cid, a, b)
        v2[a] += 1
        vpi[b] += 1
    assert v2 == ESPERADO_PHI[cid]["v2"], (cid, v2)
    assert vpi == ESPERADO_PHI[cid]["vpi"], (cid, vpi)
    # cadena ordenada de pares (a,b)
    pares = {}
    for p in comp:
        pares[p] = pares.get(p, 0) + 1
    pares_txt = " ".join("(2^%d*pi^%d)^%d" % (a, b, n)
                         for (a, b), n in sorted(pares.items()))
    # rango mod 5 con phi -> 3 (aritmetica entera exacta)
    V = caso["V"]
    E = caso["E"]
    r5 = rango_mod5(V, E)
    assert r5 == RANGO_MOD5_PHI[cid], (cid, r5)
    assert r5 == vpi[0], (cid, r5, vpi)
    lineas.append("  %s: rank=%d v2=%s vpi=%s pares=[%s] mod5_phi3=%d OK"
                  % (cid, rank, v2, vpi, pares_txt, r5))
    return rank


def main():
    lineas = []
    lineas.append("certificado_exacto.py — H1+H2 banco exacto de 29 casos")
    lineas.append("=" * 78)
    banco = construir_banco()
    assert len(banco) == 29
    nL = sum(1 for c in banco if min(c["m"], c["n"]) >= 12)
    assert nL == 22, nL
    lineas.append("casos=29 L(min_dim>=12)=22")
    gt = {}

    for caso in banco:
        cid = caso["id"]
        tipo = caso["tipo"]
        m, n = caso["m"], caso["n"]
        if tipo == "int":
            M = caso["M"]
            assert len(M) == m and len(M[0]) == n
            diag = snf_diag(M)
            assert _es_cadena_valida(diag), (cid, diag)
            cad = cadena(diag)
            if cid in CADENAS_LAP:
                assert cad == CADENAS_LAP[cid], (cid, cad)
            elif cid in DIAG_RIG:
                assert diag == DIAG_RIG[cid], (cid, diag)
            if cid.startswith("z12_"):
                gt[cid] = _verificar_z12(caso, lineas)
                continue
            else:
                lineas.append("  %s: %dx%d rank=%d cadena=%s OK"
                              % (cid, m, n, len(diag), cad))
                gt[cid] = len(diag)
        else:
            assert tipo == "phi"
            gt[cid] = _verificar_phi(caso, lineas)

    lineas.append("regresiones P6 (Laplacianos 5/16/8/24/600 y rigideces "
                  "5/16/8/24) OK")
    lineas.append("caida mod 5 (phi->3): base 470->469, trunc 508->506 OK")
    lineas.append("TODO OK: certificado_exacto.py")
    texto = "\n".join(lineas) + "\n"
    with open(SALIDA, "w", encoding="utf-8") as f:
        f.write(texto)
    gt_txt = json.dumps(gt, sort_keys=True, separators=(",", ":")) + "\n"
    with open(SALIDA_GT, "w", encoding="utf-8") as f:
        f.write(gt_txt)
    print(texto, end="")


if __name__ == "__main__":
    main()

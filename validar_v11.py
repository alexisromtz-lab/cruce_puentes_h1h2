#!/usr/bin/env python3
"""Validaciones exactas de la enmienda v1.1.0 (fuera de CLI y certificado).

Solo `int`, `fractions.Fraction` y aritmetica exacta en Z[phi]. Usa un
generador congruencial lineal con semilla fija (sin `random`, sin reloj,
sin floats y sin red). No lo ejecuta `rango_exacto.py` ni forma parte del
certificado exacto; verifica:

- `rango_bareiss` contra rango sobre `Fraction` (matrices aleatorias) y
  contra `snf_diag` (banco).
- `rho_mod_p2` contra `rho_mod_pk(..., p, 2)` (aleatorias y banco).
- `rho_phi_p2_raiz`/`rho_phi_p2_inert` contra un oraculo derivado de la
  SNF densa exacta sobre Z[phi] (matrices pequenas, p=11,2,3).
- `rango_phi_exacto` contra `dense_snf` (matrices pequenas) y contra el
  ground truth certificado del banco.
"""

from fractions import Fraction

from exacto.bancos import construir_banco
from exacto.fallback_exacto import rango_bareiss, rango_phi_exacto
from exacto.modular import (
    RAICES_P2_11,
    rho_mod_p2,
    rho_phi_p2_inert,
    rho_phi_p2_raiz,
)
from exacto.perfil_familias_invariantes import rho_mod_pk
from exacto.perfil_raices_realizabilidad import snf_diag
from exacto.perfil_truncacion_4d_snf_global import dense_snf, snf_global_auto


SEMILLA = 20261230


class Azar:
    """Generador congruencial lineal determinista de enteros."""

    def __init__(self, semilla):
        self.x = semilla & ((1 << 64) - 1)

    def sig(self):
        self.x = (6364136223846793005 * self.x
                  + 1442695040888963407) & ((1 << 64) - 1)
        return self.x >> 32

    def entre(self, lo, hi):
        return lo + self.sig() % (hi - lo + 1)


def rango_fraction(M):
    A = [[Fraction(x) for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = 1 / A[r][c]
        for i in range(r + 1, m):
            if A[i][c]:
                f = A[i][c] * inv
                for j in range(c, n):
                    A[i][j] -= f * A[r][j]
        r += 1
        if r == m:
            break
    return r


def _matriz_entera(azar, m, n):
    return [[azar.entre(-6, 6) for _ in range(n)] for _ in range(m)]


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


def _densa_phi(filas, m, n):
    return [[filas[i].get(c, (0, 0)) for c in range(n)] for i in range(m)]


def _oraculo_rho2_phi(diag, p):
    """Valor exacto esperado de rho_2 a partir de la diagonal SNF."""
    if p == 11:
        mod = 121
        counts = []
        for raiz in RAICES_P2_11:
            counts.append(sum(
                1 for a, b in diag if (a + b * raiz) % mod != 0))
        return counts[0] if counts[0] >= counts[1] else counts[1]
    mod = p * p
    return sum(1 for a, b in diag
               if not (a % mod == 0 and b % mod == 0))


def validar_bareiss(azar, banco):
    casos = 0
    for m in range(1, 5):
        for n in range(1, 5):
            for _ in range(12):
                M = _matriz_entera(azar, m, n)
                assert rango_bareiss(M) == rango_fraction(M), (m, n, M)
                casos += 1
    # Casos con filas o columnas nulas y matrices no cuadradas.
    for M in ([[0, 0], [0, 0]], [[1, 2], [2, 4]], [[0], [0], [0]],
              [[0, 0, 0]], [[2, 4, 6], [1, 2, 3]]):
        assert rango_bareiss(M) == rango_fraction(M), M
        casos += 1
    casos_banco = 0
    for caso in banco:
        if caso["tipo"] != "int":
            continue
        M = caso["M"]
        assert rango_bareiss(M) == len(snf_diag(M)), caso["id"]
        casos_banco += 1
    return casos, casos_banco


def validar_rho_mod_p2(azar, banco):
    total = 0
    for p in (11, 2, 3):
        for m in range(1, 5):
            for n in range(1, 5):
                for _ in range(8):
                    M = _matriz_entera(azar, m, n)
                    a = rho_mod_p2(M, p)
                    b = rho_mod_pk(M, p, 2)
                    assert a == b, (p, M, a, b)
                    total += 1
        # Matrices con entradas multiplos de p y de p^2.
        for _ in range(16):
            m = azar.entre(1, 4)
            n = azar.entre(1, 4)
            M = [[azar.entre(-2, 2) * p for _ in range(n)]
                 for _ in range(m)]
            assert rho_mod_p2(M, p) == rho_mod_pk(M, p, 2), (p, M)
            total += 1
    banco_n = 0
    for caso in banco:
        if caso["tipo"] != "int":
            continue
        M = caso["M"]
        for p in (11, 2, 3):
            assert rho_mod_p2(M, p) == rho_mod_pk(M, p, 2), (caso["id"], p)
            banco_n += 1
    return total, banco_n


def validar_rho_phi_p2(azar, banco):
    total = 0
    for m in range(1, 4):
        for n in range(1, 4):
            for _ in range(10):
                filas = _filas_phi(azar, m, n)
                diag = dense_snf(_densa_phi(filas, m, n))
                for p in (2, 3):
                    esperado = _oraculo_rho2_phi(diag, p)
                    assert rho_phi_p2_inert(filas, p) == esperado, (
                        p, filas, diag, esperado)
                for raiz in RAICES_P2_11:
                    mod = 121
                    esperado = sum(
                        1 for a, b in diag if (a + b * raiz) % mod != 0)
                    assert rho_phi_p2_raiz(filas, 11, raiz) == esperado, (
                        raiz, filas, diag, esperado)
                total += 1
    # Banco: oraculo exacto derivado de la SNF certificada 2^a * pi^b.
    banco_n = 0
    for caso in banco:
        if caso["tipo"] != "phi":
            continue
        filas = caso["filas"]
        comp, _etapas = snf_global_auto(filas)
        for p in (2, 3):
            if p == 2:
                esperado = sum(1 for a, _b in comp if a < 2)
            else:
                esperado = len(comp)
            assert rho_phi_p2_inert(filas, p) == esperado, (
                caso["id"], p, esperado)
        for raiz in RAICES_P2_11:
            pi_mod = (raiz - 3) % 121
            esperado = sum(
                1 for a, b in comp
                if (pow(2, a, 121) * pow(pi_mod, b, 121)) % 121 != 0)
            assert rho_phi_p2_raiz(filas, 11, raiz) == esperado, (
                caso["id"], raiz, esperado)
        banco_n += 1
    return total, banco_n


def validar_phi_exacto(azar, banco, gt):
    total = 0
    for m in range(1, 4):
        for n in range(1, 4):
            for _ in range(14):
                filas = _filas_phi(azar, m, n)
                esperado = len(dense_snf(_densa_phi(filas, m, n)))
                assert rango_phi_exacto(filas, m, n) == esperado, (
                    m, n, filas, esperado)
                total += 1
    # Casos con promocion por 2 o por pi y residual no trivial.
    casos_phi = [
        ([{0: (2, 0), 1: (0, 2)}], 1, 2),
        ([{0: (22, 0), 1: (0, 11)}], 1, 2),
        ([{0: (1, 1), 1: (3, 0)}, {0: (1, 1), 1: (3, 0)}], 2, 2),
        ([{0: (0, 0)}, {}], 2, 1),
    ]
    for filas, m, n in casos_phi:
        esperado = len(dense_snf(_densa_phi(filas, m, n)))
        assert rango_phi_exacto(filas, m, n) == esperado, (filas, esperado)
        total += 1
    banco_n = 0
    for caso in banco:
        if caso["tipo"] != "phi":
            continue
        r = rango_phi_exacto(caso["filas"], caso["m"], caso["n"])
        assert r == gt[caso["id"]], (caso["id"], r, gt[caso["id"]])
        banco_n += 1
    return total, banco_n


def main():
    import json
    import os
    aqui = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(aqui, "resultados", "ground_truth.json"),
              "r", encoding="utf-8") as f:
        gt = json.load(f, parse_float=Fraction)
    banco = construir_banco()
    azar = Azar(SEMILLA)
    a1, a2 = validar_bareiss(azar, banco)
    b1, b2 = validar_rho_mod_p2(azar, banco)
    c1, c2 = validar_rho_phi_p2(azar, banco)
    d1, d2 = validar_phi_exacto(azar, banco, gt)
    print("validar_v11: bareiss=%d+%d rho_p2=%d+%d rho_phi_p2=%d+%d phi_exacto=%d+%d OK"
          % (a1, a2, b1, b2, c1, c2, d1, d2))
    print("TODO OK: validar_v11.py")


if __name__ == "__main__":
    main()

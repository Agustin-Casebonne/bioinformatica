"""
test_nj.py - Verificación de la implementación propia de NJ (nj.py).

1. Prueba de validación: matrices incorrectas deben ser rechazadas.
2. Prueba con matriz pequeña aditiva: se construye la matriz a partir de un
   árbol conocido y NJ debe recuperar exactamente sus ramas.
3. Comparación con la implementación de referencia de Biopython
   (DistanceTreeConstructor.nj) sobre la matriz COX1: topología y ramas.

Uso:  python test_nj.py      (necesita distancias.csv en la misma carpeta)
"""
import numpy as np

from nj import (leer_matriz, validar_matriz, neighbor_joining,
                distancias_arbol)


# ---------------------------------------------------------------- 1. validación
def prueba_validacion():
    print("== 1. Validación de la matriz ==")
    buena = np.array([[0, 1, 2], [1, 0, 3], [2, 3, 0]], float)
    casos = {
        "no cuadrada": np.zeros((3, 4)),
        "no simétrica": np.array([[0, 1, 2], [1.5, 0, 3], [2, 3, 0]], float),
        "diagonal no nula": np.array([[0.1, 1, 2], [1, 0, 3], [2, 3, 0]], float),
        "distancia negativa": np.array([[0, -1, 2], [-1, 0, 3], [2, 3, 0]], float),
    }
    assert validar_matriz(buena)
    assert validar_matriz(buena + 1e-12 * np.triu(np.ones((3, 3)), 1))  # tolerancia
    for nombre, M in casos.items():
        try:
            validar_matriz(M)
            raise AssertionError(f"No se detectó: {nombre}")
        except ValueError as e:
            print(f"  OK, rechazada ({nombre}): {e}")
    print("  OK, la matriz correcta (y con error de 1e-12) se acepta\n")


# ---------------------------------------------------------------- 2. matriz aditiva
def prueba_aditiva():
    """
    Árbol conocido (sin raíz):  ((A:2,B:3):4,C:5,(D:1,E:6):2)
    Las distancias entre hojas son la suma de ramas del camino.
    """
    print("== 2. Matriz pequeña aditiva con solución conocida ==")
    nombres = ["A", "B", "C", "D", "E"]
    D = np.array([
        #  A   B   C   D   E
        [0,  5, 11,  9, 14],
        [5,  0, 12, 10, 15],
        [11, 12, 0,  8, 13],
        [9, 10,  8,  0,  7],
        [14, 15, 13, 7,  0],
    ], float)
    raiz, its = neighbor_joining(nombres, D, verbose=True)
    T = distancias_arbol(raiz, nombres)
    print("  Newick obtenido:", raiz.newick(2) + ";")
    assert np.allclose(T, D), "NJ no reproduce la matriz aditiva"
    # ramas terminales esperadas
    esperadas = {"A": 2, "B": 3, "C": 5, "D": 1, "E": 6}
    obtenidas = {}
    def rec(nodo):
        for h, l in nodo.hijos:
            if not h.hijos:
                obtenidas[h.nombre] = l
            rec(h)
    rec(raiz)
    for k, v in esperadas.items():
        assert abs(obtenidas[k] - v) < 1e-9, (k, obtenidas[k], v)
    print("  OK, ramas terminales:", {k: round(v, 6) for k, v in obtenidas.items()})
    print("  OK, la distancia sobre el árbol coincide con la matriz en los 10 pares\n")


# ---------------------------------------------------------------- 3. Biopython
def comparar_biopython(ruta="distancias.csv"):
    print("== 3. Comparación con Biopython (DistanceTreeConstructor.nj) ==")
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    nombres, D = leer_matriz(ruta)
    raiz, _ = neighbor_joining(nombres, D, verbose=False)
    T_propio = distancias_arbol(raiz, nombres)

    tri = [[float(D[i, j]) for j in range(i + 1)] for i in range(len(nombres))]
    dm = DistanceMatrix(nombres, tri)
    ref = DistanceTreeConstructor().nj(dm)
    T_ref = np.array([[ref.distance(a, b) if a != b else 0.0 for b in nombres]
                      for a in nombres])

    # Misma topología no enraizada  <=>  mismas distancias entre hojas en el árbol
    dif = np.max(np.abs(T_propio - T_ref))
    print("  Biopython (Newick):", ref.format("newick").strip())
    print(f"  Máxima diferencia en distancias sobre el árbol: {dif:.2e}")

    # ramas terminales
    print(f"  {'Hoja':<18}{'propio':>10}{'Biopython':>12}")
    prop = {}
    def rec(nodo):
        for h, l in nodo.hijos:
            if not h.hijos:
                prop[h.nombre] = l
            rec(h)
    rec(raiz)
    for n in nombres:
        cl = ref.find_any(name=n)
        print(f"  {n:<18}{prop[n]:>10.6f}{cl.branch_length:>12.6f}")
    tot_ref = ref.total_branch_length()
    from nj import aristas
    tot_prop = sum(l for _, _, l, _ in aristas(raiz))
    print(f"  {'Longitud total':<18}{tot_prop:>10.6f}{tot_ref:>12.6f}")
    assert dif < 1e-9, "Los árboles no coinciden"
    print("  OK, misma topología y mismas longitudes de rama\n")


if __name__ == "__main__":
    prueba_validacion()
    prueba_aditiva()
    comparar_biopython()
    print("Todas las pruebas superadas.")

"""
nj.py - Implementación propia de Neighbor-Joining (Saitou y Nei, 1987).

Usa la matriz de distancias p de COX1 calculada con procesar_datos.py
(incluida en el código, o leída de un CSV con --matriz), la valida, reconstruye el árbol con NJ y exporta:
  - arbol-nj.nwk            árbol sin raíz (Newick)
  - arbol-nj-enraizado.nwk  árbol enraizado en el punto medio de la rama del grupo externo
  - iteraciones-nj.csv      resumen de cada iteración (par unido, Q mínimo, ramas)
  - iteraciones-nj.json     r, Q y matriz de distancias de cada iteración
  - arbol-nj.png            representación gráfica del árbol enraizado

Uso:
  python nj.py                                  # matriz COX1 incluida, raíz en Hylobates_lar
  python nj.py --matriz distancias.csv          # leer la matriz de un CSV

Código propio. Solo se usan numpy (matrices), csv/json (E/S) y, para
dibujar, Bio.Phylo + matplotlib. No se llama a ninguna función de biblioteca
que implemente Neighbor-Joining.
"""
import argparse
import csv
import json
from io import StringIO

import numpy as np

TOL = 1e-9

# Matriz de distancias p de COX1 (5 decimales), la misma que aparece en el
# informe. Se usa cuando no se indica un archivo con --matriz.
NOMBRES_COX1 = ["Homo_sapiens", "Pan_troglodytes", "Gorilla_gorilla",
                "Pongo_pygmaeus", "Hylobates_lar"]
D_COX1 = np.array([
    [0.00000, 0.08690, 0.10895, 0.14462, 0.14916],
    [0.08690, 0.00000, 0.10052, 0.14332, 0.15499],
    [0.10895, 0.10052, 0.00000, 0.15110, 0.14462],
    [0.14462, 0.14332, 0.15110, 0.00000, 0.15305],
    [0.14916, 0.15499, 0.14462, 0.15305, 0.00000],
])


def cargar_matriz(ruta=None):
    """Lee la matriz de un CSV si se indica; si no, usa la matriz COX1 incluida."""
    if ruta:
        return leer_matriz(ruta)
    return list(NOMBRES_COX1), D_COX1.copy()


# ---------------------------------------------------------------- lectura
def leer_matriz(ruta):
    """Lee un CSV con cabecera de nombres y primera columna de nombres."""
    with open(ruta, newline="", encoding="utf-8") as f:
        filas = list(csv.reader(f))
    nombres_col = [c.strip() for c in filas[0][1:]]
    nombres_fil, valores = [], []
    for fila in filas[1:]:
        if not fila:
            continue
        nombres_fil.append(fila[0].strip())
        valores.append([float(x) for x in fila[1:]])
    if nombres_fil != nombres_col:
        raise ValueError("Los nombres de filas y columnas no coinciden")
    return nombres_col, np.array(valores, dtype=float)


def validar_matriz(D, tol=TOL):
    """Comprueba que D es cuadrada, simétrica, con diagonal nula y no negativa."""
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"La matriz no es cuadrada: {D.shape}")
    if D.shape[0] < 3:
        raise ValueError("NJ necesita al menos 3 taxones")
    if not np.all(np.isfinite(D)):
        raise ValueError("La matriz contiene valores no finitos")
    if not np.allclose(D, D.T, atol=tol):
        i, j = np.unravel_index(np.argmax(np.abs(D - D.T)), D.shape)
        raise ValueError(f"La matriz no es simétrica en ({i},{j})")
    if not np.allclose(np.diag(D), 0, atol=tol):
        raise ValueError("La diagonal no es nula")
    if np.any(D < -tol):
        raise ValueError("Hay distancias negativas")
    return True


# ---------------------------------------------------------------- árbol
class Nodo:
    def __init__(self, nombre=None, hijos=None):
        self.nombre = nombre
        self.hijos = hijos or []   # lista de (Nodo, longitud_rama)

    def newick(self, dec=6):
        if not self.hijos:
            return self.nombre
        partes = [f"{h.newick(dec)}:{l:.{dec}f}" for h, l in self.hijos]
        return "(" + ",".join(partes) + ")"

    def hojas(self):
        if not self.hijos:
            return [self.nombre]
        return [x for h, _ in self.hijos for x in h.hojas()]


# ---------------------------------------------------------------- NJ
def neighbor_joining(nombres, D, verbose=True):
    validar_matriz(D)
    D = D.astype(float).copy()
    nodos = [Nodo(n) for n in nombres]
    etiquetas = list(nombres)
    iteraciones = []
    k_interno = 1

    while len(nodos) > 3:
        n = len(nodos)
        r = D.sum(axis=1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        # Empates: con n = 4 los pares complementarios tienen exactamente el
        # mismo Q. Si varios pares empatan (dentro de TOL), se une el de menor
        # distancia d(i,j), para que el resultado no dependa del redondeo.
        q_min = Q.min()
        empatados = [(D[a, b], a, b) for a in range(n) for b in range(a + 1, n)
                     if Q[a, b] <= q_min + TOL]
        _, i, j = min(empatados)
        if i > j:
            i, j = j, i

        bi = D[i, j] / 2 + (r[i] - r[j]) / (2 * (n - 2))
        bj = D[i, j] - bi

        resto = [k for k in range(n) if k not in (i, j)]
        d_u = np.array([(D[i, k] + D[j, k] - D[i, j]) / 2 for k in resto])

        nuevo = Nodo(hijos=[(nodos[i], bi), (nodos[j], bj)])
        nombre_u = f"N{k_interno}"
        k_interno += 1

        Qlog = np.where(np.isinf(Q), None, np.round(Q, 8)).tolist()
        iteraciones.append({
            "iteracion": len(iteraciones) + 1,
            "n": n,
            "etiquetas": list(etiquetas),
            "D": np.round(D, 8).tolist(),
            "r": np.round(r, 8).tolist(),
            "Q": Qlog,
            "par": [etiquetas[i], etiquetas[j]],
            "Q_min": float(Q[i, j]),
            "rama_i": float(bi),
            "rama_j": float(bj),
            "nuevo_nodo": nombre_u,
            "dist_nuevo": {etiquetas[k]: float(d) for k, d in zip(resto, d_u)},
        })
        if verbose:
            print(f"Iteración {len(iteraciones)} (n={n}): une {etiquetas[i]} y "
                  f"{etiquetas[j]}  Q={Q[i, j]:.5f}  ramas {bi:.5f} / {bj:.5f}")

        # nueva matriz: nodos restantes + nodo nuevo al final
        D = np.block([[D[np.ix_(resto, resto)], d_u[:, None]],
                      [d_u[None, :], np.zeros((1, 1))]])
        nodos = [nodos[k] for k in resto] + [nuevo]
        etiquetas = [etiquetas[k] for k in resto] + [nombre_u]

    # unión final de los tres nodos restantes
    a = (D[0, 1] + D[0, 2] - D[1, 2]) / 2
    b = (D[0, 1] + D[1, 2] - D[0, 2]) / 2
    c = (D[0, 2] + D[1, 2] - D[0, 1]) / 2
    raiz = Nodo(hijos=[(nodos[0], a), (nodos[1], b), (nodos[2], c)])
    iteraciones.append({
        "iteracion": len(iteraciones) + 1, "n": 3,
        "etiquetas": list(etiquetas), "D": np.round(D, 8).tolist(),
        "par": list(etiquetas), "ramas_finales": [float(a), float(b), float(c)],
    })
    if verbose:
        print(f"Unión final: {etiquetas[0]} {a:.5f}, {etiquetas[1]} {b:.5f}, "
              f"{etiquetas[2]} {c:.5f}")
    for x in (a, b, c):
        if x < -TOL:
            print("AVISO: rama negativa en la unión final")
    for it in iteraciones[:-1]:
        if it["rama_i"] < -TOL or it["rama_j"] < -TOL:
            print(f"AVISO: rama negativa en la iteración {it['iteracion']}")
    return raiz, iteraciones


# ---------------------------------------------------------------- utilidades
def aristas(raiz):
    """Lista de aristas (padre, hijo, longitud) con ids de nodo."""
    out = []
    def rec(nodo):
        for h, l in nodo.hijos:
            out.append((id(nodo), id(h), l, h))
            rec(h)
    rec(raiz)
    return out


def distancias_arbol(raiz, nombres):
    """Distancia entre hojas medida sobre el árbol (suma de ramas)."""
    ady, hoja_id = {}, {}
    for p, h, l, nodo in aristas(raiz):
        ady.setdefault(p, []).append((h, l))
        ady.setdefault(h, []).append((p, l))
        if not nodo.hijos:
            hoja_id[nodo.nombre] = h
    T = np.zeros((len(nombres), len(nombres)))
    for a, na in enumerate(nombres):
        dist = {hoja_id[na]: 0.0}
        pila = [hoja_id[na]]
        while pila:
            u = pila.pop()
            for v, l in ady.get(u, []):
                if v not in dist:
                    dist[v] = dist[u] + l
                    pila.append(v)
        for b, nb in enumerate(nombres):
            T[a, b] = dist[hoja_id[nb]]
    return T


def enraizar_grupo_externo(raiz, externo):
    """Enraiza en el punto medio de la rama que lleva al grupo externo."""
    # construir grafo no dirigido
    ady = {}
    nodos = {id(raiz): raiz}
    for p, h, l, nodo in aristas(raiz):
        nodos[h] = nodo
        ady.setdefault(p, []).append((h, l))
        ady.setdefault(h, []).append((p, l))
    hoja = next(k for k, v in nodos.items() if v.nombre == externo and not v.hijos)
    vecino, l = ady[hoja][0]

    def construir(u, padre):
        hijos = [(construir(v, u), lv) for v, lv in ady.get(u, []) if v != padre]
        if not hijos:
            return Nodo(nodos[u].nombre)
        return Nodo(hijos=hijos)

    lado_interno = construir(vecino, hoja)
    return Nodo(hijos=[(lado_interno, l / 2), (Nodo(externo), l / 2)])


def guardar(raiz, iteraciones, nombres, D, externo, prefijo=""):
    with open(prefijo + "arbol-nj.nwk", "w") as f:
        f.write(raiz.newick() + ";\n")
    enr = enraizar_grupo_externo(raiz, externo)
    with open(prefijo + "arbol-nj-enraizado.nwk", "w") as f:
        f.write(enr.newick() + ";\n")
    with open(prefijo + "iteraciones-nj.json", "w", encoding="utf-8") as f:
        json.dump(iteraciones, f, indent=2, ensure_ascii=False)
    with open(prefijo + "iteraciones-nj.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["iteracion", "n", "par", "Q_min", "rama_1", "rama_2", "rama_3",
                    "nuevo_nodo", "distancias_nuevo_nodo"])
        for it in iteraciones:
            if "ramas_finales" in it:
                w.writerow([it["iteracion"], 3, "+".join(it["par"]), "",
                            *[f"{x:.6f}" for x in it["ramas_finales"]], "", ""])
            else:
                w.writerow([it["iteracion"], it["n"], "+".join(it["par"]),
                            f"{it['Q_min']:.6f}", f"{it['rama_i']:.6f}",
                            f"{it['rama_j']:.6f}", "", it["nuevo_nodo"],
                            "; ".join(f"{k}={v:.6f}" for k, v in it["dist_nuevo"].items())])
    T = distancias_arbol(raiz, nombres)
    with open(prefijo + "ajuste-nj.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["par", "distancia_p", "distancia_arbol", "residuo"])
        for a in range(len(nombres)):
            for b in range(a + 1, len(nombres)):
                w.writerow([f"{nombres[a]}-{nombres[b]}", f"{D[a, b]:.6f}",
                            f"{T[a, b]:.6f}", f"{T[a, b] - D[a, b]:+.6f}"])
    return enr


def dibujar(newick, ruta_png, titulo):
    from Bio import Phylo
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    arbol = Phylo.read(StringIO(newick), "newick")
    arbol.ladderize()
    fig, ax = plt.subplots(figsize=(8, 4.5))
    Phylo.draw(arbol, axes=ax, do_show=False,
               branch_labels=lambda c: f"{c.branch_length:.4f}" if c.branch_length else "")
    ax.set_title(titulo)
    ax.set_xlabel("Distancia p (sustituciones por sitio)")
    ax.set_ylabel("")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(ruta_png, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Neighbor-Joining propio")
    ap.add_argument("--matriz", default=None, help="CSV opcional con la matriz")
    ap.add_argument("--externo", default="Hylobates_lar")
    args = ap.parse_args()

    nombres, D = cargar_matriz(args.matriz)
    validar_matriz(D)
    print(f"Matriz {D.shape[0]}x{D.shape[1]} válida: cuadrada, simétrica, "
          f"diagonal nula, sin negativos.")
    raiz, its = neighbor_joining(nombres, D)
    enr = guardar(raiz, its, nombres, D, args.externo)
    total = sum(l for _, _, l, _ in aristas(raiz))
    print(f"Longitud total del árbol: {total:.5f}")
    print("Sin raíz:   ", raiz.newick() + ";")
    print("Enraizado:  ", enr.newick() + ";")
    dibujar(enr.newick() + ";", "arbol-nj.png",
            f"Árbol Neighbor-Joining (COX1), enraizado con {args.externo}")
    print("Figura guardada en arbol-nj.png")


if __name__ == "__main__":
    main()
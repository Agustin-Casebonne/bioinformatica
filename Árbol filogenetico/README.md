# Árbol filogenético de cinco primates (COX1): Neighbor-Joining

Implementación propia de Neighbor-Joining (NJ) sobre la matriz de distancias p
del gen mitocondrial COX1, y comparación con UPGMA.

Autores: Agustín Darío Casebonne, Jaime Rivero Santana

## Archivos

| Archivo | Origen | Descripción |
|---|---|---|
| `procesar_datos.py` | Proporcionado | Extracción y validación de COX1, alineamiento, distancias p, UPGMA |
| `generar_animacion.py` | Proporcionado | Animación de las secuencias, matrices y pasos de UPGMA |
| `nj.py` | Propio | Lectura y validación de la matriz, Neighbor-Joining, exportación y figura |
| `test_nj.py` | Propio | Pruebas: validación, matriz aditiva conocida, comparación con Biopython |
| `Árbol filogenético Práctica A.pdf` | Propio | Informe de la práctica |

## Requisitos

- Python 3.10 o superior
- `numpy`, `biopython`, `matplotlib`

```
pip install numpy biopython matplotlib
```

## Ejecución

```
python procesar_datos.py     # genera distancias.csv y el árbol UPGMA (necesita genbank/)
python nj.py                 # árbol NJ a partir de distancias.csv
python test_nj.py            # pruebas de verificación
```

Opciones de `nj.py`: `--matriz <csv>` (por defecto, matriz COX1 incluida en el script) y
`--externo <taxón>` para enraizar (por defecto `Hylobates_lar`).

## Salidas de `nj.py`

- `arbol-nj.nwk`: árbol sin raíz (Newick)
- `arbol-nj-enraizado.nwk`: enraizado en el punto medio de la rama del grupo externo
- `iteraciones-nj.csv`: par unido, Q mínimo, ramas y distancias al nodo nuevo en cada paso
- `iteraciones-nj.json`: matriz de distancias, r y Q completos de cada iteración
- `ajuste-nj.csv`: distancia p, distancia sobre el árbol y residuo de cada par
- `arbol-nj.png`: figura del árbol enraizado

## Bibliotecas y código propio

El algoritmo NJ está escrito a mano en `nj.py`. `numpy` se usa solo para
operar con matrices, `csv`/`json` para entrada y salida, y `Bio.Phylo` +
`matplotlib` para dibujar el árbol. `Bio.Phylo.TreeConstruction.DistanceTreeConstructor`
se usa únicamente en `test_nj.py` como referencia para comparar.

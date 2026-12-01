"""Ejercicio 3: tres proteínas célebres contra el genoma humano (tblastn local)."""
import subprocess
from pathlib import Path
from urllib.request import urlopen

carpeta = Path(__file__).resolve().parent

# Las tres proteínas célebres elegidas 
proteinas = {
    "P69905": "Hemoglobina (subunidad alfa): transporta oxígeno en los glóbulos rojos.",
    "P02144": "Mioglobina: almacena oxígeno en el músculo.",
    "P01178": "Oxitocina (precursor): hormona del parto, la lactancia y el vínculo social.",
}

# =========================================================
# 1. Información y archivos FASTA de las tres proteínas
# =========================================================
print("=" * 60)
print(" LAS TRES PROTEÍNAS")
print("=" * 60)
fasta_total = ""
for accesion, informacion in proteinas.items():
    fasta = urlopen(f"https://rest.uniprot.org/uniprotkb/{accesion}.fasta").read().decode()
    fasta_total += fasta
    print(informacion)
    print("  ", fasta.split("\n")[0])

# Las tres en un único FASTA: así basta con lanzar BLAST una sola vez
fichero_consulta = carpeta / "tres_proteinas.fasta"
fichero_consulta.write_text(fasta_total)
print(f"\nFASTA con las tres proteínas guardado en {fichero_consulta.name}")

# =========================================================
# 2. Una sola búsqueda BLAST contra el genoma humano local
# =========================================================
# tblastn: la consulta es una proteína y la base de datos es ADN (el genoma),
# que BLAST traduce en los 6 marcos de lectura.
print("\nLanzando tblastn contra el genoma humano (puede tardar bastantes minutos)...")
# BLAST no admite espacios en la ruta de la base de datos ("Ejercicios Sesión 4"),
# así que lo ejecutamos desde dentro de bd/ (cwd) y usamos solo los nombres
comando = [
    "tblastn",
    "-query", "../tres_proteinas.fasta",
    "-db", "genoma_humano",
    "-evalue", "1e-5",
    "-max_target_seqs", "3",
    "-num_threads", "4",
    "-outfmt", "6 qseqid stitle pident length evalue sstart send",
]
salida = subprocess.run(comando, capture_output=True, text=True, check=True,
                        cwd=carpeta / "bd")

# =========================================================
# 3. Resultados
# =========================================================
print("\n" + "=" * 60)
print(" RESULTADOS")
print("=" * 60)
for linea in salida.stdout.strip().split("\n"):
    proteina, cromosoma, identidad, longitud, evalue, inicio, fin = linea.split("\t")
    print(f"{proteina:25} {cromosoma.split()[0]:12} identidad: {float(identidad):5.1f}%  "
          f"longitud: {longitud:>4}  e-value: {float(evalue):.1e}  posición: {inicio}-{fin}")

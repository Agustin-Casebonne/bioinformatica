"""Ejercicio 1: Alerta epidemiológica (BLAST de una secuencia 16S, online y local)."""
import os
import subprocess
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

# from Bio.Blast import NCBIWWW, NCBIXML   # (versión NCBI, ver más abajo)
from dotenv import load_dotenv

carpeta = Path(__file__).resolve().parent

# El servidor pide un correo identificativo; se lee del fichero .env (no se sube a GitHub)
load_dotenv()
correo = os.getenv("NCBI_EMAIL")
# NCBIWWW.email = correo

# Servicio BLAST online del EBI (European Bioinformatics Institute)
EBI = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


def blast_ebi(programa, base_datos, tipo, secuencia, n=5):
    """Lanza un BLAST en el EBI, espera a que termine y devuelve el informe en texto."""
    datos = urlencode({"email": correo, "program": programa, "database": base_datos,
                       "stype": tipo, "sequence": secuencia,
                       "scores": n, "alignments": n}).encode()
    trabajo = urlopen(f"{EBI}/run", data=datos).read().decode()
    print(f"Trabajo enviado: {trabajo}")
    # Preguntamos cada 10 segundos si ha terminado
    while urlopen(f"{EBI}/status/{trabajo}").read().decode() != "FINISHED":
        time.sleep(10)
    return urlopen(f"{EBI}/result/{trabajo}/out").read().decode()

# Muestra clínica de líquido cefalorraquídeo (LCR)
# .strip() quita el espacio que trae la secuencia al principio
secuencia_paciente_lcr = " GACGGCAGCACAGAGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA".strip()

# Guardamos la secuencia en FASTA para usarla en el BLAST local
fasta_paciente = carpeta / "paciente_lcr.fasta"
fasta_paciente.write_text(f">paciente_lcr\n{secuencia_paciente_lcr}\n")

# =========================================================
# 1. BLAST ONLINE
# =========================================================
# Versión original con el NCBI (desactivada): la búsqueda se quedaba en cola
# indefinidamente (ver README).
#
# print("=" * 60)
# print(" BLAST ONLINE (NCBI): blastn contra 16S_ribosomal_RNA")
# print("=" * 60)
#
# handle = NCBIWWW.qblast("blastn", "rRNA_typestrains/16S_ribosomal_RNA",
#                         secuencia_paciente_lcr, hitlist_size=5)
# resultado = NCBIXML.read(handle)
# handle.close()
#
# for alineamiento in resultado.alignments:
#     hsp = alineamiento.hsps[0]
#     identidad = 100 * hsp.identities / hsp.align_length
#     print(f"{alineamiento.hit_def[:70]}")
#     print(f"   identidad: {identidad:.1f}%   e-value: {hsp.expect:.2e}")

# Versión actual con el EBI: blastn contra los ARN ribosómicos de procariotas (em_rrna_pro)
print("=" * 60)
print(" BLAST ONLINE (EBI): blastn contra ARN ribosómico de procariotas")
print("=" * 60)
informe = blast_ebi("blastn", "em_rrna_pro", "dna", secuencia_paciente_lcr)

# Cada resultado del informe empieza por ">": nombre, identidad y e-value
for bloque in informe.split("\n>")[1:]:
    descripcion = " ".join(bloque.split("Length=")[0].split())
    identidad = bloque.split("Identities = ")[1].split(",")[0]
    evalue = bloque.split("Expect = ")[1].split(",")[0].split()[0]
    print(descripcion)
    print(f"   identidad: {identidad}   e-value: {evalue}")

# =========================================================
# 2. BLAST LOCAL (base de datos descargada en bd/)
# =========================================================
print("\n" + "=" * 60)
print(" BLAST LOCAL: blastn contra 16S_ribosomal_RNA")
print("=" * 60)

# BLAST no admite espacios en la ruta de la base de datos ("Ejercicios Sesión 4"),
# así que lo ejecutamos desde dentro de bd/ (cwd) y usamos solo los nombres
comando = [
    "blastn",
    "-query", "../paciente_lcr.fasta",
    "-db", "16S_ribosomal_RNA",
    "-max_target_seqs", "5",
    "-outfmt", "6 stitle pident evalue",
]
salida = subprocess.run(comando, capture_output=True, text=True, check=True,
                        cwd=carpeta / "bd")

for linea in salida.stdout.strip().split("\n"):
    titulo, identidad, evalue = linea.split("\t")
    print(f"{titulo[:70]}")
    print(f"   identidad: {float(identidad):.1f}%   e-value: {float(evalue):.2e}")

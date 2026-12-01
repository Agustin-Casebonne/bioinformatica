"""Ejercicio 4: El árbol de la vida (blastp de la hemoglobina alfa humana)."""
import os
import time
from urllib.parse import urlencode
from urllib.request import urlopen

# from Bio.Blast import NCBIWWW, NCBIXML   # (versión NCBI, ver más abajo)
from dotenv import load_dotenv

load_dotenv()
correo = os.getenv("NCBI_EMAIL")
# NCBIWWW.email = correo

# Servicio BLAST online del EBI (European Bioinformatics Institute)
EBI = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


def blast_ebi(programa, base_datos, tipo, secuencia, n=10):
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


# Hemoglobina alfa humana: UniProt P69905
fasta = urlopen("https://rest.uniprot.org/uniprotkb/P69905.fasta").read().decode()
print(fasta)

# =========================================================
# 1. blastp (proteína contra proteína)
# =========================================================
# Versión original con el NCBI contra nr (desactivada): la búsqueda se quedaba
# en cola indefinidamente (ver README).
#
# handle = NCBIWWW.qblast("blastp", "nr", fasta, hitlist_size=10)
# resultado = NCBIXML.read(handle)
# handle.close()
#
# print("=" * 60)
# print(" LOS 10 MEJORES RESULTADOS (NCBI, nr)")
# print("=" * 60)
# for numero, alineamiento in enumerate(resultado.alignments, start=1):
#     hsp = alineamiento.hsps[0]
#     identidad = 100 * hsp.identities / hsp.align_length
#     print(f"{numero:2}. {alineamiento.hit_def[:90]}")
#     print(f"    identidad: {identidad:.1f}%   score: {hsp.score}   e-value: {hsp.expect:.2e}")

# Versión actual con el EBI contra UniProtKB, la base de datos de proteínas
# del EBI equivalente a nr (todas las proteínas conocidas)
print("Buscando en UniProtKB (puede tardar varios minutos)...\n")
informe = blast_ebi("blastp", "uniprotkb", "protein", fasta)

# =========================================================
# 2. Los 10 mejores resultados
# =========================================================
print("=" * 60)
print(" LOS 10 MEJORES RESULTADOS (EBI, UniProtKB)")
print("=" * 60)
# Cada resultado del informe empieza por ">": nombre, identidad, score y e-value
for numero, bloque in enumerate(informe.split("\n>")[1:], start=1):
    descripcion = " ".join(bloque.split("Length=")[0].split())
    identidad = bloque.split("Identities = ")[1].split(",")[0]
    score = bloque.split("Score = ")[1].split(",")[0]
    evalue = bloque.split("Expect = ")[1].split(",")[0].split()[0]
    print(f"{numero:2}. {descripcion}")
    print(f"    identidad: {identidad}   score: {score}   e-value: {evalue}")

"""Ejercicio 2: La caza de enzimas industriales (blastx)."""
import os
import time
from urllib.parse import urlencode
from urllib.request import urlopen

# from Bio.Blast import NCBIWWW, NCBIXML   # (versión NCBI, ver más abajo)
from Bio.Seq import Seq
from dotenv import load_dotenv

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


# ADN ambiental extraído de una fuente termal (secuencia codificante cruda)
adn_geiser = "CTCTCCTGGGACCTGGCCAAGGTGCGCACCGACCTGCCCCTGGAGGTGGACTTCGCCAAAAGGCGGGAGC"

# =========================================================
# 1. ¿Qué significa no conocer la dirección ni el marco de lectura?
# =========================================================
# El ADN tiene dos hebras y cada una se puede leer en 3 marcos (empezando en
# la base 1, 2 o 3). Hay 6 traducciones posibles y solo una es la proteína real.
print("=" * 60)
print(" LAS 6 POSIBLES TRADUCCIONES")
print("=" * 60)
adn = Seq(adn_geiser)
for hebra, secuencia in [("+", adn), ("-", adn.reverse_complement())]:
    for marco in range(3):
        trozo = secuencia[marco:]
        trozo = trozo[: len(trozo) // 3 * 3]  # solo codones completos
        print(f"Hebra {hebra}, marco {marco + 1}: {trozo.translate()}")

# =========================================================
# 2. blastx: traduce el ADN en los 6 marcos y busca en proteínas
# =========================================================
# Versión original con el NCBI (desactivada): la búsqueda se quedaba en cola
# indefinidamente (ver README).
#
# print("\n" + "=" * 60)
# print(" BLASTX contra Swiss-Prot (NCBI)")
# print("=" * 60)
# handle = NCBIWWW.qblast("blastx", "swissprot", adn_geiser, hitlist_size=5)
# resultado = NCBIXML.read(handle)
# handle.close()
#
# for alineamiento in resultado.alignments:
#     hsp = alineamiento.hsps[0]
#     identidad = 100 * hsp.identities / hsp.align_length
#     print(f"{alineamiento.hit_def[:90]}")
#     print(f"   identidad: {identidad:.1f}%   e-value: {hsp.expect:.2e}   marco: {hsp.frame}")
#
# mejor = resultado.alignments[0]
# print("\nProteína descubierta:", mejor.hit_def)
# print("Marco de lectura en el que se encontró:", mejor.hsps[0].frame)

# Versión actual con el EBI: blastx contra Swiss-Prot (uniprotkb_swissprot)
print("\n" + "=" * 60)
print(" BLASTX contra Swiss-Prot (EBI)")
print("=" * 60)
print("Buscando (puede tardar unos minutos)...\n")

informe = blast_ebi("blastx", "uniprotkb_swissprot", "dna", adn_geiser)

# Cada resultado del informe empieza por ">": nombre, identidad, e-value y marco
resultados = []
for bloque in informe.split("\n>")[1:]:
    descripcion = " ".join(bloque.split("Length=")[0].split())
    identidad = bloque.split("Identities = ")[1].split(",")[0]
    evalue = bloque.split("Expect = ")[1].split(",")[0].split()[0]
    marco = bloque.split("Frame = ")[1].split()[0]
    resultados.append((descripcion, marco))
    print(descripcion)
    print(f"   identidad: {identidad}   e-value: {evalue}   marco: {marco}")

# El primer resultado (el de menor e-value) es la proteína descubierta
print("\nProteína descubierta:", resultados[0][0])
print("Marco de lectura en el que se encontró:", resultados[0][1])

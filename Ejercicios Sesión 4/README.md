# Práctica 3 (Sesión 4): búsquedas con BLAST

Grupo 14: Agustín Darío Casebonne y Jaime Rivero Santana

## Contenido de la carpeta

| Archivo | Descripción |
|---|---|
| `ejercicio1_meningitis.py` | Ejercicio 1: identificación de la bacteria del LCR (BLAST online y local) |
| `ejercicio2_geiser.py` | Ejercicio 2: proteína codificada por el ADN del géiser (blastx online) |
| `ejercicio3_genoma_humano.py` | Ejercicio 3: tres proteínas contra el genoma humano local (tblastn) |
| `ejercicio4_arbol_vida.py` | Ejercicio 4: hemoglobina alfa humana contra una base de datos de proteínas (blastp online) |
| `paciente_lcr.fasta` | Secuencia del paciente en FASTA (la genera el ejercicio 1) |
| `tres_proteinas.fasta` | Las tres proteínas del ejercicio 3 en un único FASTA (la genera el ejercicio 3) |
| `bd/` | Bases de datos locales de BLAST (no se incluye por su tamaño, ver "Preparación") |

## Fundamentos teóricos

**BLAST** (Basic Local Alignment Search Tool) busca en una base de datos las secuencias más parecidas a una secuencia problema. En lugar de alinear la consulta con toda la base de datos mediante programación dinámica, como Smith-Waterman, BLAST busca primero palabras cortas coincidentes (semillas) y solo extiende el alineamiento a partir de ellas. Así es mucho más rápido, a cambio de no garantizar el alineamiento óptimo.

Según el tipo de la consulta y de la base de datos se usa un programa u otro:

| Programa | Consulta | Base de datos | Uso en esta práctica |
|---|---|---|---|
| `blastn` | ADN | ADN | Ejercicio 1 |
| `blastx` | ADN traducido en 6 marcos | Proteínas | Ejercicio 2 |
| `tblastn` | Proteína | ADN traducido en 6 marcos | Ejercicio 3 |
| `blastp` | Proteína | Proteínas | Ejercicio 4 |

Para cada resultado (*hit*) interpretamos:

- **Identidad:** porcentaje de posiciones iguales en el alineamiento.
- **Score (puntuación):** valor del alineamiento según la matriz de sustitución y las penalizaciones por huecos.
- **E-value:** número de resultados con esa puntuación que se esperaría encontrar por azar en una base de datos de ese tamaño. Cuanto más cerca de 0, más fiable es el resultado.
- **HSP** (*High-scoring Segment Pair*): cada tramo alineado. Una misma secuencia puede tener varios HSP.

**BLAST online o local.** En la versión online la búsqueda se hace en los servidores de un centro público (NCBI o EBI) y no hay que descargar nada, pero depende de su cola de trabajos y de la conexión. En la versión local (BLAST+) la base de datos se descarga y se formatea con `makeblastdb`. Esto requiere espacio en disco, pero la búsqueda no depende de terceros y suele ser mucho más rápida.

## Preparación

### Programas

Además del entorno de Python del repositorio (Biopython y python-dotenv), hace falta BLAST+:

```bash
brew install blast
```

### Bases de datos locales

Se guardan en `bd/`, que está en `.gitignore` porque el genoma humano ocupa varios GB. Para crearlas desde la carpeta `Ejercicios Sesión 4`:

```bash
mkdir bd
cd bd
curl -O https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz
gunzip bacteria.16SrRNA.fna.gz
makeblastdb -in bacteria.16SrRNA.fna -dbtype nucl -out 16S_ribosomal_RNA
curl -O https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
makeblastdb -in Homo_sapiens.GRCh38.dna.primary_assembly.fa -dbtype nucl -out genoma_humano
cd ..
```

| Base de datos | Origen | Contenido |
|---|---|---|
| `16S_ribosomal_RNA` | RefSeq (NCBI), 16S rRNA de bacterias | 26.888 secuencias |
| `genoma_humano` | Ensembl, ensamblaje GRCh38 | 194 secuencias (cromosomas y fragmentos), unos 3.100 millones de bases |

Incidencias durante la preparación:

1. Primero descargamos la base de datos 16S ya formateada que distribuye el NCBI, pero BLAST+ (versión 2.17.0, en macOS con Apple Silicon) no podía abrirla. Daba el error `MDB_INVALID: File is not an LMDB file`. Lo resolvimos descargando las secuencias en FASTA desde RefSeq y creando la base de datos nosotros con `makeblastdb`.
2. BLAST no admite espacios en la ruta de una base de datos, y el nombre de la carpeta, "Ejercicios Sesión 4", tiene espacios. Al terminar `makeblastdb` salía este aviso, aunque la base de datos se creaba correctamente:
   ```
   BLAST Database error: No alias or index file found for nucleotide database [/Users/.../bioinformatica/Ejercicios] ...
   ```
   Por eso los scripts ejecutan BLAST desde dentro de `bd/` (parámetro `cwd` de `subprocess.run`) y usan solo el nombre de la base de datos.

### Correo electrónico

Los servicios BLAST online piden un correo electrónico identificativo. Los scripts lo leen del fichero `.env` de la raíz del repositorio (variable `NCBI_EMAIL`), que no se sube a GitHub.

## Ejecución

Desde la raíz del repositorio (`bioinformatica`):

```bash
cd "Ejercicios Sesión 4"
../.venv/bin/python ejercicio1_meningitis.py
../.venv/bin/python ejercicio2_geiser.py
../.venv/bin/python ejercicio3_genoma_humano.py
../.venv/bin/python ejercicio4_arbol_vida.py
```

## Problema con el BLAST online del NCBI y cambio al EBI

Primero hicimos las búsquedas online de los ejercicios 1, 2 y 4 con `NCBIWWW.qblast` de Biopython, que envía la búsqueda a los servidores del NCBI. Esa versión sigue en los scripts, comentada, para que se pueda ver.

Durante varios días el NCBI no llegó a ejecutar ninguna búsqueda. Lo probamos a distintas horas y desde dos conexiones diferentes: la red de la universidad (RedIRIS) y una red doméstica o móvil (Telefónica). Los síntomas fueron estos:

1. El script se quedaba esperando sin mostrar resultados y, a los 10 minutos, Biopython mostraba este aviso:
   ```
   BiopythonWarning: BLAST request GB5C5GTT014 is taking longer than 10 minutes, consider re-issuing it
   ```
   Lo dejamos esperando más de una hora y la búsqueda no terminó.
2. Consultamos el estado de las búsquedas directamente en el NCBI a partir de su identificador (RID), por ejemplo GB5C5GTT014 y GBEEXCE3016. Todas seguían en `Status=WAITING`, es decir, en cola sin llegar a empezar. Lo mismo ocurrió con una búsqueda mínima (megablast) contra la base de datos `core_nt`, así que el problema no dependía de nuestra consulta ni de la base de datos elegida.
3. En uno de los intentos, el servidor cerró la conexión al enviar la búsqueda:
   ```
   http.client.RemoteDisconnected: Remote end closed connection without response
   ```
4. Desde la red de la universidad, el servicio del EBI también rechazó temporalmente los envíos (*"You have been temporarily blocked from submitting new sequence analysis jobs"*). Esto se debe a su política de uso justo, porque muchos usuarios comparten la misma dirección IP de salida.

Como el código era correcto y el fallo estaba en el servicio del NCBI, cambiamos la parte online al **BLAST del EBI** (European Bioinformatics Institute). El EBI ejecuta el mismo programa BLAST del NCBI en sus propios servidores y lo ofrece mediante un servicio web REST. Biopython no tiene una función equivalente a `qblast` para el EBI, así que cada script incluye una pequeña función, `blast_ebi`, que:

1. Envía la secuencia, el programa y la base de datos (`/run`) y recibe un identificador de trabajo.
2. Consulta el estado del trabajo cada 10 segundos (`/status`) hasta que vale `FINISHED`.
3. Descarga el informe de resultados en texto (`/result/.../out`).

Después, cada script recorre el informe. Cada resultado empieza por `>`, y de él se extraen la descripción completa, la identidad (`Identities`), el e-value (`Expect`) y, en `blastx`, el marco de lectura (`Frame`).

Con el EBI la búsqueda online terminó en menos de un minuto.

El EBI no tiene exactamente las mismas bases de datos que el NCBI, así que usamos las equivalentes:

| Ejercicio | Base de datos NCBI (original) | Base de datos EBI (actual) |
|---|---|---|
| 1 | `rRNA_typestrains/16S_ribosomal_RNA` (16S de cepas tipo) | `em_rrna_pro` (ARN ribosómico de procariotas de ENA) |
| 2 | `swissprot` | `uniprotkb_swissprot` (Swiss-Prot, la misma colección revisada manualmente) |
| 4 | `nr` (proteínas no redundantes) | `uniprotkb` (UniProtKB completa: Swiss-Prot y TrEMBL) |

---

## Ejercicio 1: Alerta epidemiológica

**Objetivo:** identificar la bacteria presente en el líquido cefalorraquídeo (LCR) de un paciente a partir de un fragmento del gen del ARN ribosómico 16S, y decidir si es una emergencia.

**Por qué el 16S:** el gen del ARN ribosómico 16S está en todas las bacterias. Tiene zonas muy conservadas y zonas variables propias de cada especie, por eso es el marcador estándar para identificar bacterias. Se compara ADN con ADN, así que el programa adecuado es `blastn`.

**Desarrollo:** la secuencia del enunciado empieza por un espacio, que se elimina con `.strip()`. Después se guarda en `paciente_lcr.fasta` y se busca dos veces:

1. **Online**, en el EBI, contra el ARN ribosómico de procariotas.
2. **En local**, con BLAST+, contra la base de datos `16S_ribosomal_RNA` de `bd/`. Pedimos los 5 mejores resultados en formato tabular (`-outfmt "6 stitle pident evalue"`).

**Resultado local:**

| Organismo | Identidad | E-value |
|---|---|---|
| *Neisseria meningitidis* (NR_104946.1) | 100,0 % | 4,6e-23 |
| *Neisseria weaveri*, *N. dentiae*, *N. zoodegmatis* y *Morococcus cerebrosus* | 98,2 % | 2,1e-21 |

**Resultado online (EBI, `em_rrna_pro`):**

| Secuencia | Organismo | Identidad | E-value |
|---|---|---|---|
| MW261324.1 | *Neisseria meningitidis*, 16S parcial | 100 % (56/56) | 9e-21 |
| MW261322.1 | *Neisseria meningitidis*, 16S parcial | 100 % (56/56) | 9e-21 |
| MW261321.1 | *Neisseria meningitidis*, 16S parcial | 100 % (56/56) | 9e-21 |
| MW261318.1 | *Neisseria meningitidis*, 16S parcial | 100 % (56/56) | 9e-21 |
| MT279997.1 | *Neisseria meningitidis*, 16S parcial | 100 % (56/56) | 9e-21 |

Los 5 mejores resultados online son secuencias 16S de *N. meningitidis* aisladas de distintas muestras, todas con un 100 % de identidad. La base de datos del EBI contiene muchas secuencias de una misma especie, mientras que la local de RefSeq solo tiene una secuencia de referencia por cepa tipo. Por eso online aparecen 5 *N. meningitidis* y en local una sola, seguida de otras especies del género. Los e-values son distintos (9e-21 frente a 4,6e-23) porque dependen del tamaño de cada base de datos. Las dos búsquedas llevan a la misma conclusión.

**Conclusión: sí es una emergencia.** La secuencia coincide al 100 % con *Neisseria meningitidis* (meningococo), que causa la meningitis meningocócica. Es una infección grave, puede ser mortal en pocas horas y se contagia por vía respiratoria. Requiere tratamiento antibiótico inmediato del paciente, profilaxis de sus contactos cercanos y notificación a salud pública. En la búsqueda local, los siguientes resultados son especies cercanas (otras *Neisseria* y *Morococcus*, de la misma familia) con un 98,2 %. La especie se distingue porque solo *N. meningitidis* alcanza el 100 %.

**Online frente a local:** la búsqueda local devolvió el resultado en menos de un segundo, sin depender de ningún servidor externo. La online depende de la disponibilidad del servicio, como se vio con el NCBI.

---

## Ejercicio 2: El enigma del géiser

**Objetivo:** averiguar qué proteína codifica un fragmento de ADN obtenido en una fuente termal, sin saber qué hebra ni qué marco de lectura le corresponden.

**Qué significa no conocer la hebra ni el marco:** el ADN tiene dos hebras complementarias y la proteína puede estar codificada en cualquiera de ellas. Además, los codones se leen de tres en tres, así que cada hebra se puede leer empezando en la base 1, 2 o 3. En total hay **6 marcos de lectura posibles** y, normalmente, solo uno da la proteína real. El script muestra primero las 6 traducciones, obtenidas con `Seq.translate()` y `reverse_complement()` de Biopython. A simple vista no se puede saber cuál es la correcta.

**Cómo se ha hecho la búsqueda:** con `blastx`, que traduce la secuencia de ADN en los 6 marcos y compara cada traducción con una base de datos de proteínas. Así BLAST indica a la vez qué proteína es y en qué marco está codificada. Se busca en Swiss-Prot porque sus proteínas están revisadas manualmente y su función está bien anotada.

**Las 6 traducciones:**

```
Hebra +, marco 1: LSWDLAKVRTDLPLEVDFAKRRE
Hebra +, marco 2: SPGTWPRCAPTCPWRWTSPKGGS
Hebra +, marco 3: LLGPGQGAHRPAPGGGLRQKAG
Hebra -, marco 1: APAFWRSPPPGAGRCAPWPGPRR
Hebra -, marco 2: LPPFGEVHLQGQVGAHLGQVPGE
Hebra -, marco 3: SRLLAKSTSRGRSVRTLARSQE
```

**Resultado de `blastx` (EBI, Swiss-Prot):**

| Proteína (UniProt) | Organismo | Identidad | E-value | Marco |
|---|---|---|---|---|
| P19821, DNA polimerasa I termoestable | *Thermus aquaticus* | 100 % (23/23) | 1e-08 | +1 |
| P80194, DNA polimerasa I termoestable | *Thermus caldophilus* | 70 % (16/23) | 0,004 | +1 |
| P52028, DNA polimerasa I termoestable | *Thermus thermophilus* HB8 | 70 % (16/23) | 0,004 | +1 |
| O52225, DNA polimerasa I termoestable | *Thermus filiformis* | 73 % (16/22) | 0,004 | +1 |
| P30313, DNA polimerasa I termoestable | *Thermus thermophilus* | 68 % (15/22) | 0,017 | +1 |

**Proteína descubierta:** la **DNA polimerasa I termoestable de *Thermus aquaticus*** (gen *polA*, UniProt P19821), conocida como **Taq polimerasa**.

**Marco de lectura:** hebra directa, marco +1. Corresponde a la traducción `LSWDLAKVRTDLPLEVDFAKRRE`, que coincide al 100 % (23 de 23 aminoácidos) con un fragmento de la Taq polimerasa.

**Interpretación:**

- Solo uno de los 6 marcos produce una proteína real. Los otros 5 dan secuencias sin parecido con ninguna proteína conocida. `blastx` lo resuelve automáticamente al probar los 6.
- El resultado encaja con el origen de la muestra. *Thermus aquaticus* es una bacteria termófila que se aisló en las fuentes termales del parque de Yellowstone, y su polimerasa resiste temperaturas cercanas a los 95 °C. El ADN de la muestra también es muy rico en G y C, algo típico de los organismos termófilos.
- Es una enzima industrial de gran importancia. La Taq polimerasa es la que se usa en la PCR (reacción en cadena de la polimerasa), porque sigue funcionando después de los ciclos de calentamiento que separan las hebras de ADN.
- El resto de resultados son las polimerasas homólogas de otras especies del género *Thermus*, con un 68-73 % de identidad. Su e-value es mucho mayor porque el fragmento es corto (23 aminoácidos). Solo la de *T. aquaticus* coincide por completo.

---

## Ejercicio 3: Proteínas célebres en el genoma humano

**Objetivo:** elegir tres proteínas conocidas, obtener su información y su FASTA, y localizarlas en el genoma humano descargado en local.

**Proteínas elegidas** (obtenidas de UniProt):

| Proteína | UniProt | Gen | Función |
|---|---|---|---|
| Hemoglobina, subunidad alfa | P69905 | HBA1 | Transporte de oxígeno en los glóbulos rojos |
| Mioglobina | P02144 | MB | Almacenamiento de oxígeno en el músculo |
| Oxitocina-neurofisina 1 (precursor) | P01178 | OXT | Hormona del parto, la lactancia y el vínculo social |

**Desarrollo:**

- Las secuencias se descargan del servicio REST de UniProt y se guardan **juntas** en `tres_proteinas.fasta`. Como BLAST procesa todas las secuencias de un FASTA, basta con **una sola ejecución** para las tres proteínas.
- La consulta es una proteína y la base de datos es ADN (el genoma), así que se usa `tblastn`, que traduce el genoma en los 6 marcos de lectura.
- Parámetros: `-evalue 1e-5` para descartar coincidencias débiles, `-max_target_seqs 3` (como máximo 3 cromosomas por proteína) y `-num_threads 4` para acelerar la búsqueda.

**Resultados** (resumidos, posiciones en pares de bases):

| Proteína | Cromosoma | Posición | Identidad | E-value | Interpretación |
|---|---|---|---|---|---|
| Hemoglobina alfa | 16 | 172.913-173.597 | 71,4 % y 97,7 % | 1,7e-54 | Gen HBA2 |
| Hemoglobina alfa | 16 | 176.717-177.408 | 71,4 % y 97,7 % | 8,2e-54 | Gen HBA1 |
| Hemoglobina alfa | 16 | 153.890-169.085 y 180.487-181.105 | 47-70 % | 1,8e-35 a 2,1e-09 | Otros genes del grupo alfa (zeta, mu, theta) |
| Hemoglobina alfa | 11 | 5.226.574-5.269.687 | 38-50 % | 3,8e-12 a 2,0e-06 | Grupo de genes de la globina beta (parálogos) |
| Mioglobina | 22 | 35.607.300-35.617.257 | 83,9-100 % | 6,6e-41 | Gen MB |
| Oxitocina | 20 | 3.071.656-3.072.415 | 74,6-95,3 % | 4,6e-43 | Gen OXT |
| Oxitocina | 20 | 3.082.981-3.083.181 | 89,6 % | 1,4e-32 | Gen de la vasopresina (AVP) |

**Interpretación:**

- **Cada proteína aparece dividida en varios HSP.** En el genoma, los genes eucariotas están formados por exones (que codifican la proteína) separados por intrones (que no la codifican y se eliminan en el ARN mensajero). `tblastn` alinea cada exón por separado. Por ejemplo, los dos HSP de HBA1 (176.717-177.136 y 177.280-177.408) son dos exones distintos del mismo gen.
- **Hemoglobina alfa:** los genes HBA1 y HBA2 están en el cromosoma 16 y codifican la misma proteína, por eso aparecen dos resultados casi idénticos. Las coincidencias más débiles en el cromosoma 16 son otros genes de la familia alfa. Las del cromosoma 11 (alrededor del 40 %) corresponden a la familia de la globina beta. Las globinas alfa y beta proceden de la duplicación de un gen ancestral, por lo que son **parálogas**: se parecen, pero mucho menos que dos copias del mismo gen.
- **Mioglobina:** aparece solo en el cromosoma 22, con una identidad de hasta el 100 %. También es una globina, pero se separó de las hemoglobinas hace mucho tiempo, de modo que la búsqueda con el umbral elegido la localiza solo en su propio gen.
- **Oxitocina:** el gen OXT está en el cromosoma 20. Unas 10.000 bases más allá aparece un segundo resultado: el gen de la vasopresina, una hormona muy parecida que se originó por duplicación del mismo gen ancestral y que está justo al lado en el genoma.
- Las identidades inferiores al 100 % se deben a que algunos resultados son genes parecidos de la misma familia (no la propia proteína) o a que el alineamiento no cubre el exón completo.

---

## Ejercicio 4: El árbol de la vida

**Objetivo:** buscar con `blastp` las proteínas más parecidas a la hemoglobina alfa humana en una gran base de datos de proteínas, mostrar los 10 mejores resultados y comentarlos.

**Desarrollo:** la secuencia se descarga de UniProt (P69905). Como se compara una proteína con proteínas, se usa `blastp`. El enunciado pide buscar en `nr` (NCBI). Por el problema descrito antes, la búsqueda se hace en `uniprotkb` (EBI), que también reúne prácticamente todas las proteínas conocidas.

**Resultados:**

| N.º | Entrada (UniProt) | Descripción | Organismo | Identidad | Score (bits) | E-value |
|---|---|---|---|---|---|---|
| 1 | TR:Q5R9M5 | Proteína no caracterizada DKFZp468J1717 | *Pongo abelii* (orangután de Sumatra) | 100 % (142/142) | 286 | 6e-98 |
| 2 | TR:A0A341AFD2 | Hemoglobina alfa | *Neophocaena asiaeorientalis* (marsopa sin aleta) | 100 % (142/142) | 286 | 6e-98 |
| 3 | TR:D1MGQ2 | Alfa-1-globina (gen HBA2) | *Homo sapiens* | 100 % (142/142) | 286 | 6e-98 |
| 4 | SP:P69907 | Hemoglobina alfa | *Pan troglodytes* (chimpancé) | 100 % (142/142) | 286 | 6e-98 |
| 5 | SP:P69906 | Hemoglobina alfa | *Pan paniscus* (bonobo) | 100 % (142/142) | 286 | 6e-98 |
| 6 | SP:P69905 | Hemoglobina alfa (la propia consulta) | *Homo sapiens* | 100 % (142/142) | 286 | 6e-98 |
| 7 | TR:A0A0K2BMD8 | Cadena alfa 2 mutante | *Homo sapiens* | 99 % (141/142) | 286 | 1e-97 |
| 8 | TR:A0A2J8R2J5 | Hemoglobina alfa 1 | *Pongo abelii* (orangután de Sumatra) | 99 % (140/142) | 284 | 7e-97 |
| 9 | SP:P01923 | Hemoglobina alfa | *Gorilla gorilla gorilla* (gorila) | 99 % (140/141) | 283 | 1e-96 |
| 10 | TR:A0A2K6R518 | Hemoglobina alfa 1 | *Rhinopithecus roxellana* (mono dorado chato) | 99 % (140/142) | 283 | 1e-96 |

**Comentario:**

- **Todos los resultados tienen e-values del orden de 1e-97**, prácticamente cero. Ninguna de estas coincidencias puede deberse al azar. Los scores son casi iguales (283-286 bits) porque las secuencias solo se diferencian en 0, 1 o 2 aminoácidos.
- **Aparece la propia consulta** (P69905, puesto 6) y otras entradas humanas: el producto del gen HBA2 (puesto 3), que codifica exactamente la misma proteína que HBA1, y una variante mutante (puesto 7). Esto se debe a que la base de datos contiene la proteína humana varias veces, en entradas revisadas (Swiss-Prot, prefijo `SP`) y sin revisar (TrEMBL, prefijo `TR`). Con `nr` del NCBI pasaría algo parecido, porque agrupa las secuencias idénticas pero conserva variantes y entradas de distintas fuentes.
- **El orden entre resultados empatados no tiene significado biológico.** Los seis primeros tienen el mismo score y el mismo e-value, así que da igual que el humano aparezca en el puesto 6.
- **Casi todos los demás resultados son primates:** chimpancé y bonobo (100 %), gorila y orangután (99 %) y un mono del Viejo Mundo, *Rhinopithecus* (99 %). Coincide con el árbol de la vida: cuanto más cercana es una especie a la humana, más parecida es su hemoglobina. La hemoglobina alfa es una proteína muy conservada, porque su función de transporte de oxígeno limita mucho los cambios que se pueden acumular sin perjudicar al organismo. Por eso entre los grandes simios es idéntica o casi idéntica.
- **Resultado llamativo:** la entrada A0A341AFD2, de la marsopa sin aleta (un cetáceo), aparece con un 100 % de identidad. No es lo esperado, porque los cetáceos están mucho más alejados de los humanos que el resto de primates de la lista. Es una entrada de TrEMBL, anotada automáticamente y sin revisión manual (nivel de evidencia PE=3), así que lo más probable es que sea un error de la base de datos, como una contaminación con ADN humano en la secuenciación, y no un caso real. Esto muestra que los resultados de BLAST deben interpretarse con criterio, sobre todo cuando proceden de entradas no revisadas.
- Lo mismo pasa con el primer resultado, una "proteína no caracterizada" de orangután. Es una entrada de TrEMBL que no tiene nombre funcional, pero su secuencia es la de la hemoglobina alfa.
- Para ver especies más alejadas (otros mamíferos, aves, peces) habría que pedir muchos más resultados, porque los primeros puestos los ocupan los organismos más cercanos y las entradas redundantes.

# Genomica-Evolutiva

# Análisis Filogenético de DENV-3 en Sudamérica (2020–2025) y el contexto epidemiológico 

> ⚠️ **Nota importante**
> Por políticas de acceso de datos de **GISAID**, las secuencias nucleotídicas crudas (`.fasta`) no se redistribuyen públicamente en este repositorio. Se incluyen los identificadores de acceso (`EPI_ISL`), metadatos geocodificados, el árbol filogenético enraizado (`.treefile`) y las plantillas de anotación para reproducir la visualización en **iTOL**.

---

## Descripción del Proyecto

Este proyecto analiza la historia evolutiva, diversidad de linajes y dinámica de dispersión geográfica del virus **Dengue serotipo 3 (DENV-3)** en Sudamérica durante el período **2020–2025**. El estudio aborda el reciente resurgimiento epidemiológico del genotipo III en la región mediante la integración de genómica comparativa y análisis filogeográfico.

A partir de un conjunto curado de $828$ genomas completos (región codificante ORF) geocodificados, se implementa un flujo de trabajo bioinformático reproducible que combina **submuestreo espacio-temporalmente balanceado (PAST)**, alineamiento múltiple con **MAFFT** e inferencia filogenética de Máxima Verosimilitud enraizada con **IQ-TREE**, permitiendo reconstruir las rutas de introducción y expansión de los linajes circulantes (`3III_B.3.1`, `3III_B.3.2` y `3III_C.1`).

![Distribución Geográfica de DENV-3](DENV3_2020_2025.png)


## Hipótesis

1. **Estructura de Linajes y Corredores Geográficos:** La circulación reciente de DENV-3 en Sudamérica está estructurada en clados monofiléticos geográficamente diferenciados dentro del Genotipo III, distinguiendo una expansión continental liderada por el linaje `3III_B.3.2` frente a una circulación restringida al corredor andino-noroccidental (`3III_C.1`).
2. **Origen y Radiación Epidémica:** Las secuencias basales del linaje `3III_B.3.1` aisladas en el norte de Sudamérica (Guayana Francesa, 2020) preceden evolutivamente a la radiación masiva y multi-país ocurrida entre 2023 y 2025.
3. **Mitigación del Sesgo de Muestreo:** La aplicación de un submuestreo probabilístico espacial y temporalmente balanceado (*PAST / LCUBE*) permite recuperar la topología evolutiva y las transiciones entre países sin la distorsión generada por el sobremuestreo genómico en brotes locales.

---

## Objetivos

### Objetivo General
Reconstruir la historia evolutiva y los patrones de dispersión espacio-temporal de los linajes del genotipo III de DENV-3 circulantes en Sudamérica entre 2020 y 2025 mediante inferencia filogenética de Máxima Verosimilitud.

### Objetivos Específicos
1. **Curaduría y Geocodificación de Datos:** Depurar secuencias genómicas completas (ORF) y asignar coordenadas geográficas precisas a los registros epidemiológicos sudamericanos ($n = 828$).
2. **Submuestreo Representativo:** Seleccionar una submuestra balanceada ($n = 200$) mediante el algoritmo **PAST** que preserve la diversidad filogenética, geográfica y temporal de la región.
3. **Alineamiento Múltiple:** Generar un alineamiento genómico de alta precisión integrando el genoma de referencia prototipo de DENV-3 (`NC_001475.2`, cepa H87) como grupo externo (*outgroup*).
4. **Inferencia Filogenética ML:** Estimar el modelo óptimo de sustitución nucleotídica (*ModelFinder*) y reconstruir la filogenia enraizada evaluando el soporte estadístico de los nodos (*UFBoot* y *SH-aLRT*).
5. **Visualización Filogeográfica:** Mapear los linajes virales y países de aislamiento sobre la topología final para identificar eventos de introducción y transmisión transfronteriza.

---

## Datos y Muestras

El estudio utiliza secuencias genómicas completas (ORF) y metadatos epidemiológicos descargados de **GISAID (EpiArbo)** junto con la secuencia de referencia oficial de **NCBI RefSeq**:

* **Organismo:** *Orthoflavivirus denguei* — Serotipo 3 (DENV-3, Genotipo III).
* **Archivos principales:**
  * `Metadata_DENV3_geocoded_828_filtrado.csv`: Base de datos curada con $828$ registros geocodificados de Sudamérica (2020–2025).
  * `DENV3_PAST_ready.csv`: Submuestra final de $200$ genomas seleccionados mediante PAST.
  * `DENV3_ref_NC_001475.fasta`: Genoma de referencia DENV-3 cepa H87 (Genotipo I, RefSeq `NC_001475.2`), utilizado como *outgroup* para enraizar el árbol.
* **Distribución de la submuestra por país ($n = 200$):**
  * **Brasil:** $135$ secuencias
  * **Guayana Francesa:** $19$ secuencias
  * **Ecuador:** $15$ secuencias
  * **Perú:** $15$ secuencias
  * **Colombia:** $14$ secuencias
  * **Paraguay:** $2$ secuencias

---

## Metodología y Herramientas

El flujo de trabajo integra herramientas de línea de comandos en entorno **Unix/macOS (Bash)** y programación estadística en **R**.

### Lenguajes y Librerías Principales
* **Bash:** Automatización de descarga desde NCBI, concatenación de archivos FASTA y ejecución de alineamiento e inferencia filogenética.
* **R (`tidyverse`, `tidygeocoder`, `ape`, `BalancedSampling`):** Limpieza de metadatos, geocodificación mediante APIs de **Photon** y **ArcGIS**, ejecución del algoritmo **PAST** (*LCUBE*) y generación de capas de anotación para iTOL.

### Herramientas Bioinformáticas Externas
* **GISAID (EpiArbo)** (`https://gisaid.org/`): Obtención de genomas completos y asignación inicial de linajes.
* **NCBI Entrez Direct / RefSeq** (`NC_001475.2`): Descarga del genoma de referencia externo.
* **MAFFT** (`v7`, `--auto`): Alineamiento múltiple de secuencias genómicas completas ($201$ secuencias, $11,041$ sitios nucleotídicos).
* **IQ-TREE** (`ModelFinder`, `UFBoot`, `SH-aLRT`): Selección automática del mejor modelo evolutivo por criterio BIC y reconstrucción filogenética de Máxima Verosimilitud enraizada.
* **iTOL** (`https://itol.embl.de/`): Visualización interactiva, ordenamiento de ramas (*ladderize*) y anotación mediante anillos concéntricos de país y linaje.

---

## Flujo de Trabajo (Workflow)

El pipeline ejecuta los siguientes pasos secuenciales:

1. **Curaduría y Geocodificación (R):** Filtrado de secuencias completas con metadatos válidos ($n = 828$) y conversión de localidades administrativas a coordenadas geográficas (`lat`, `lon`) usando **Photon** y **ArcGIS**.
2. **Submuestreo Espacio-Temporal Balanceado (R — PAST):** Aplicación del muestreo cúbico (*LCUBE*) para extraer $200$ secuencias representativas sin sesgo geográfico ni temporal, estandarizando las cabeceras en formato `EPI_ISL_ID_DENV3_Linaje_Pais_Localidad_Fecha`.
3. **Incorporación de Outgroup y Alineamiento (Bash + MAFFT):** Unión de las $200$ secuencias sudamericanas con la referencia `NC_001475.2` y alineamiento múltiple automático.
4. **Reconstrucción Filogenética ML (IQ-TREE):** Evaluación de modelos evolutivos mediante **ModelFinder** (`-m MFP`), cálculo de soporte con $1,000$ réplicas de *Ultrafast Bootstrap* (`-bb 1000`) y *SH-aLRT* (`-alrt 1000`), y enraizamiento directo (`-o`).
5. **Anotación Filogeográfica (R + iTOL):** Generación de archivos `DATASET_COLORSTRIP` y `TREE_COLORS` para mapear países y linajes sobre la topología final.


<p align="center">
  <img src="https://raw.githubusercontent.com/EvangelistaJulio/Genomica-Evolutiva/main/curacion_datos.png" alt="Flujo de descarga y curación de datos DENV-3" width="900">
</p>


<img width="1890" height="1004" alt="DENGUE virus-3" src="https://github.com/user-attachments/assets/0971a0a1-a4e4-44e5-9f17-5d0acecc8128" />

<p align="center">
  <img src="https://raw.githubusercontent.com/EvangelistaJulio/Genomica-Evolutiva/main/DENGUE.virus-3.png" alt="Árbol Rectangular DENV-3" width="48%">
  <img src="https://raw.githubusercontent.com/EvangelistaJulio/Genomica-Evolutiva/main/DENV3_circular.png" alt="Árbol Circular DENV-3" width="48%">
</p>

---

## Ejecutar

Para reproducir los pasos de descarga de referencia, alineamiento e inferencia filogenética desde la terminal:

```bash
# 1. Descargar genoma de referencia DENV-3 (NC_001475.2) y concatenar con la submuestra PAST
curl -s "[https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001475.2&rettype=fasta&retmode=text](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001475.2&rettype=fasta&retmode=text)" > DENV3_ref_NC_001475.fasta
cat DENV3_ref_NC_001475.fasta DENV3_submuestra_PAST_200.fasta > DENV3_PAST_200_con_ref.fasta

# 2. Alineamiento múltiple con MAFFT
mafft --auto --thread -1 DENV3_PAST_200_con_ref.fasta > DENV3_PAST_200_con_ref_aln.fasta

# 3. Inferencia filogenética de Máxima Verosimilitud enraizada con IQ-TREE
OUTGROUP_ID=$(head -n 1 DENV3_PAST_200_con_ref_aln.fasta | sed 's/^>//' | awk '{print $1}')

iqtree -s DENV3_PAST_200_con_ref_aln.fasta \
       -m MFP \
       -bb 1000 \
       -alrt 1000 \
       -o "$OUTGROUP_ID" \
       -nt AUTO \
       -pre DENV3_PAST_200_ROOTED

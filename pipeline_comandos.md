# Pipeline reproducible --- comandos
**Documento operativo --- comandos de terminal y RStudio**
> Ejecutar los comandos por bloques y comprobar cada salida antes de
> continuar. Los valores entre `<...>` deben sustituirse por valores
> reales. Los comandos de ejemplo utilizan `DRR707944` y Ubuntu/WSL.
# PARTE A --- PIPELINE BIOINFORMÁTICO (Linux/WSL)
## A1. Variables y estructura del proyecto
``` bash
# Crear el proyecto en el sistema de archivos Linux (recomendado para WSL)
mkdir -p ~/plastisphere_pipeline
cd ~/plastisphere_pipeline

# Variables editables a cualquier secuencia de interes o en un futuro una propia
SAMPLE="DRR707944"
THREADS=1

# Directorios
mkdir -p data/raw data/fastq
mkdir -p databases/CARD databases/PAZy
mkdir -p results/fastqc/raw results/fastqc/clean results/fastp
mkdir -p results/assembly results/quast results/prodigal
mkdir -p results/rgi results/blastp results/tables results/R
mkdir -p logs scripts
```

## A2. Crear entorno Conda

``` bash
conda create -n plastisphere -c conda-forge -c bioconda \
  sra-tools fastqc fastp megahit quast prodigal blast seqtk seqkit rgi -y

conda activate plastisphere
```

## A3. Registrar versiones

``` bash
conda list > logs/conda_packages.txt
prefetch --version > logs/sra_toolkit_version.txt 2>&1
fastqc --version > logs/fastqc_version.txt 2>&1
fastp --version > logs/fastp_version.txt 2>&1
megahit --version > logs/megahit_version.txt 2>&1
quast.py --version > logs/quast_version.txt 2>&1
prodigal -v > logs/prodigal_version.txt 2>&1
blastp -version > logs/blast_version.txt 2>&1
```

## A4. Descargar y validar SRA

``` bash
prefetch "$SAMPLE" --output-directory data/raw

vdb-validate "data/raw/${SAMPLE}/${SAMPLE}.sra" \
  2>&1 | tee "logs/${SAMPLE}_vdb_validate.log"
```

## A5. Convertir SRA a FASTQ

``` bash
mkdir -p data/fastq

fasterq-dump "data/raw/${SAMPLE}/${SAMPLE}.sra" \
  --split-files \
  --threads "$THREADS" \
  --outdir data/fastq \
  2>&1 | tee "logs/${SAMPLE}_fasterq_dump.log"

# Comprimir FASTQ
gzip data/fastq/"${SAMPLE}"_1.fastq
gzip data/fastq/"${SAMPLE}"_2.fastq
```

> Si la corrida es single-end, no habrá dos archivos mate; adaptar los
> pasos posteriores a single-end. Confirmar el tipo de corrida en los
> metadatos SRA.

## A6. FastQC inicial

``` bash
fastqc \
  data/fastq/"${SAMPLE}"_1.fastq.gz \
  data/fastq/"${SAMPLE}"_2.fastq.gz \
  --outdir results/fastqc/raw \
  --threads "$THREADS" \
  2>&1 | tee "logs/${SAMPLE}_fastqc_raw.log"
```

## A7. Filtrado con fastp

``` bash
fastp \
  -i data/fastq/"${SAMPLE}"_1.fastq.gz \
  -I data/fastq/"${SAMPLE}"_2.fastq.gz \
  -o results/fastp/"${SAMPLE}_clean_1.fastq.gz" \
  -O results/fastp/"${SAMPLE}_clean_2.fastq.gz" \
  --detect_adapter_for_pe \
  --cut_front \
  --cut_tail \
  --qualified_quality_phred 20 \
  --unqualified_percent_limit 30 \
  --length_required 50 \
  --thread "$THREADS" \
  -h results/fastp/"${SAMPLE}_fastp.html" \
  -j results/fastp/"${SAMPLE}_fastp.json" \
  2>&1 | tee "logs/${SAMPLE}_fastp.log"
```

## A8. FastQC posterior

``` bash
fastqc \
  results/fastp/"${SAMPLE}_clean_1.fastq.gz" \
  results/fastp/"${SAMPLE}_clean_2.fastq.gz" \
  --outdir results/fastqc/clean \
  --threads "$THREADS" \
  2>&1 | tee "logs/${SAMPLE}_fastqc_clean.log"
```

## A9. Ensamblaje MEGAHIT --- datos completos

``` bash
megahit \
  -1 results/fastp/"${SAMPLE}_clean_1.fastq.gz" \
  -2 results/fastp/"${SAMPLE}_clean_2.fastq.gz" \
  -o results/assembly/"${SAMPLE}_megahit" \
  --out-prefix "${SAMPLE}" \
  -t "$THREADS" \
  --min-contig-len 500 \
  2>&1 | tee "logs/${SAMPLE}_megahit.log"
```

## A10. Evaluación QUAST

``` bash
quast.py \
  results/assembly/"${SAMPLE}_megahit"/"${SAMPLE}".contigs.fa \
  -o results/quast/"${SAMPLE}" \
  --threads "$THREADS" \
  2>&1 | tee "logs/${SAMPLE}_quast.log"
```

## A11. Predicción de genes con Prodigal

``` bash
prodigal \
  -i results/assembly/"${SAMPLE}_megahit"/"${SAMPLE}".contigs.fa \
  -o results/prodigal/"${SAMPLE}_genes.gff" \
  -a results/prodigal/"${SAMPLE}_proteins.faa" \
  -d results/prodigal/"${SAMPLE}_genes.fna" \
  -f gff \
  -p meta \
  2>&1 | tee "logs/${SAMPLE}_prodigal.log"
```

## A12. Preparar copia de proteínas para RGI

``` bash
sed '/^>/! s/\*$//' \
  results/prodigal/"${SAMPLE}_proteins.faa" \
  > results/prodigal/"${SAMPLE}_proteins_RGI.faa"
```

## A13. CARD/RGI --- descargar la base por separado

1.  Descargar el archivo `card.json` desde la página oficial de CARD y
    guardarlo en `databases/CARD/card.json`.
2.  No asumir que instalar RGI descarga automáticamente la base CARD
    local.
3.  Si se dispone de una URL oficial directa y vigente, puede
    descargarse con `wget`:

``` bash
# Sustituir por la URL oficial vigente de descarga de card.json
CARD_JSON_URL="<URL_OFICIAL_CARD_JSON>"

wget -O databases/CARD/card.json "$CARD_JSON_URL"
```

4.  Cargar la base local:

``` bash
rgi load \
  --card_json databases/CARD/card.json \
  --local \
  2>&1 | tee logs/rgi_load_CARD.log
```

5.  Ejecutar RGI:

``` bash
rgi main \
  -i results/prodigal/"${SAMPLE}_proteins_RGI.faa" \
  -o results/rgi/"${SAMPLE}_RGI" \
  -t protein \
  -a DIAMOND \
  -n "$THREADS" \
  -d wgs \
  --local \
  2>&1 | tee "logs/${SAMPLE}_RGI.log"
```

## A14. PAZy --- descargar referencias

Descargar desde el recurso oficial vigente de PAZy: - FASTA de proteínas
verificadas con secuencia. - CSV de metadatos correspondiente.

Guardar como:

``` text
databases/PAZy/PAZy_verified.fasta
databases/PAZy/PAZy_metadata.csv
```

Si los endpoints oficiales siguen disponibles, las rutas previamente
utilizadas fueron:

``` bash
wget -O databases/PAZy/PAZy_verified.fasta \
  "https://api.pazy.eu/api/proteins/fasta/?verified=true&has_sequence=true"

wget -O databases/PAZy/PAZy_metadata.csv \
  "https://api.pazy.eu/api/proteins/csv/?verified=true&has_sequence=true"
```

Verificar que ambos archivos se descargaron correctamente y que
corresponden a la misma versión/fecha de PAZy.

## A15. Construir base BLASTP

``` bash
makeblastdb \
  -in databases/PAZy/PAZy_verified.fasta \
  -dbtype prot \
  -parse_seqids \
  -out databases/PAZy/PAZy_db

blastdbcmd -db databases/PAZy/PAZy_db -info
```

## A16. BLASTP contra PAZy

``` bash
blastp \
  -query results/prodigal/"${SAMPLE}_proteins_RGI.faa" \
  -db databases/PAZy/PAZy_db \
  -out results/blastp/"${SAMPLE}_PAZy_hits.tsv" \
  -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
  -evalue 1e-5 \
  -max_target_seqs 10 \
  -num_threads "$THREADS" \
  2>&1 | tee "logs/${SAMPLE}_blastp_PAZy.log"
```

## A17. Subconjunto opcional --- SOLO prueba técnica

No ejecutar este bloque para producir resultados biológicos finales. Se
utiliza únicamente para comprobar que las herramientas funcionan en
equipos con recursos limitados.

``` bash
mkdir -p results/subsample

seqtk sample -s100 \
  results/fastp/"${SAMPLE}_clean_1.fastq.gz" \
  100000 | gzip > results/subsample/"${SAMPLE}_sub_1.fastq.gz"

seqtk sample -s100 \
  results/fastp/"${SAMPLE}_clean_2.fastq.gz" \
  100000 | gzip > results/subsample/"${SAMPLE}_sub_2.fastq.gz"
```

Comprobar número de lecturas:

``` bash
zcat results/subsample/"${SAMPLE}_sub_1.fastq.gz" | awk 'END {print NR/4}'
zcat results/subsample/"${SAMPLE}_sub_2.fastq.gz" | awk 'END {print NR/4}'
```

Prueba de ensamblaje del subconjunto:

``` bash
megahit \
  -1 results/subsample/"${SAMPLE}_sub_1.fastq.gz" \
  -2 results/subsample/"${SAMPLE}_sub_2.fastq.gz" \
  -o results/assembly/"${SAMPLE}_megahit_test" \
  --out-prefix "${SAMPLE}_test" \
  -t 1 \
  --min-contig-len 500
```

## A18. Conteos rápidos y revisión de salidas

``` bash
grep -c "^>" results/assembly/"${SAMPLE}_megahit"/"${SAMPLE}".contigs.fa
grep -c "^>" results/prodigal/"${SAMPLE}_proteins.faa
ls -lh results/fastp results/assembly results/quast results/prodigal results/rgi results/blastp
```

# PARTE B --- ANÁLISIS Y GRÁFICOS EN RSTUDIO

## B1. Archivo de entrada

Colocar la tabla construida a partir de BLASTP + metadatos PAZy en:

``` text
results/tables/PAZy_candidates.csv
```

Debe contener las columnas:

``` text
sample,contig,protein_id,reference_id,reference_name,polymer,identity_percent,alignment_length,evalue,qcov_percent,partial_status,contig_length,protein_length_aa
```

## B2. Script R --- importar, validar, resumir y graficar

Guardar el siguiente contenido como `scripts/PAZy_visualizacion.R` o
ejecutarlo en RStudio desde la raíz del proyecto.

``` r
# ============================================
# PAZy: resumen y gráficos descriptivos
# ============================================

# 1. Definir directorio del proyecto
# Cambiar esta ruta por la ruta real en cada computadora.
setwd("RUTA/COMPLETA/plastisphere_pipeline")

# 2. Crear carpeta de salida
dir.create("results/R", recursive = TRUE, showWarnings = FALSE)

# 3. Importar tabla
pazy <- read.csv(
  "results/tables/PAZy_candidates.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 4. Validar columnas necesarias
columnas_requeridas <- c(
  "sample", "contig", "protein_id", "reference_id",
  "reference_name", "polymer", "identity_percent",
  "alignment_length", "evalue", "qcov_percent",
  "partial_status", "contig_length", "protein_length_aa"
)

faltantes <- setdiff(columnas_requeridas, names(pazy))
if (length(faltantes) > 0) {
  stop("Faltan columnas: ", paste(faltantes, collapse = ", "))
}

# 5. Validaciones básicas
if (nrow(pazy) == 0) stop("La tabla PAZy no contiene filas.")
if (anyNA(pazy$identity_percent) || anyNA(pazy$qcov_percent)) {
  warning("Hay valores NA en identidad o cobertura; revisar tabla.")
}

# 6. Ordenar y conservar todas las alineaciones
pazy_detallado <- pazy[, columnas_requeridas]
pazy_detallado <- pazy_detallado[
  order(pazy_detallado$protein_id, pazy_detallado$evalue),
]

# 7. Exportar tabla detallada
write.csv(
  pazy_detallado,
  "results/R/PAZy_individual_alignments.csv",
  row.names = FALSE
)

# 8. Resumen por proteína
# Los máximos de identidad y cobertura son independientes;
# no representan necesariamente la misma alineación.
resumen_proteinas <- aggregate(
  cbind(identity_percent, qcov_percent, alignment_length) ~ protein_id,
  data = pazy_detallado,
  FUN = max
)

numero_referencias <- aggregate(
  reference_id ~ protein_id,
  data = pazy_detallado,
  FUN = function(x) length(unique(x))
)
names(numero_referencias)[2] <- "number_of_references"

resumen_proteinas <- merge(
  resumen_proteinas,
  numero_referencias,
  by = "protein_id"
)

write.csv(
  resumen_proteinas,
  "results/R/PAZy_summary_by_protein.csv",
  row.names = FALSE
)

# 9. Gráfico 1: número de referencias por proteína
tabla_referencias <- as.data.frame(
  table(pazy_detallado$protein_id)
)
names(tabla_referencias) <- c("protein_id", "number_of_alignments")

png(
  "results/R/PAZy_number_of_references.png",
  width = 1800, height = 1200, res = 200
)
barplot(
  tabla_referencias$number_of_alignments,
  names.arg = tabla_referencias$protein_id,
  col = "steelblue",
  main = "Alineaciones PAZy por proteína candidata",
  xlab = "Proteína candidata",
  ylab = "Número de alineaciones"
)
dev.off()

# 10. Gráfico 2: identidad porcentual por alineación
pazy_ordenado <- pazy_detallado[
  order(pazy_detallado$identity_percent),
]
etiquetas <- paste(
  pazy_ordenado$protein_id,
  pazy_ordenado$reference_name,
  sep = " - "
)

png(
  "results/R/PAZy_identity_percent.png",
  width = 2000, height = 1400, res = 200
)
par(mar = c(5, 12, 4, 2))
barplot(
  pazy_ordenado$identity_percent,
  names.arg = etiquetas,
  horiz = TRUE,
  las = 1,
  col = "steelblue",
  main = "Identidad porcentual de alineaciones PAZy",
  xlab = "Identidad (%)",
  xlim = c(0, 100),
  cex.names = 0.8
)
par(mar = c(5, 4, 4, 2))
dev.off()

# 11. Gráfico 3: cobertura de consulta por alineación
pazy_cobertura <- pazy_detallado[
  order(pazy_detallado$qcov_percent),
]
etiquetas_cobertura <- paste(
  pazy_cobertura$protein_id,
  pazy_cobertura$reference_name,
  sep = " - "
)

png(
  "results/R/PAZy_query_coverage.png",
  width = 2000, height = 1400, res = 200
)
par(mar = c(5, 12, 4, 2))
barplot(
  pazy_cobertura$qcov_percent,
  names.arg = etiquetas_cobertura,
  horiz = TRUE,
  las = 1,
  col = "darkseagreen3",
  main = "Cobertura de consulta de alineaciones PAZy",
  xlab = "Cobertura de consulta (%)",
  xlim = c(0, 100),
  cex.names = 0.8
)
par(mar = c(5, 4, 4, 2))
dev.off()

# 12. Gráfico 4: identidad frente a cobertura
# Etiquetas compactas para reducir superposición.
png(
  "results/R/PAZy_identity_vs_coverage.png",
  width = 1800, height = 1400, res = 200
)
plot(
  pazy_detallado$identity_percent,
  pazy_detallado$qcov_percent,
  pch = 19,
  col = "steelblue",
  xlim = c(0, 100),
  ylim = c(0, 100),
  xlab = "Identidad (%)",
  ylab = "Cobertura de consulta (%)",
  main = "Identidad vs. cobertura de alineaciones PAZy"
)
text(
  pazy_detallado$identity_percent,
  pazy_detallado$qcov_percent,
  labels = pazy_detallado$reference_name,
  pos = 3,
  cex = 0.7
)
dev.off()

# 13. Mensaje final
cat(
  "Análisis descriptivo PAZy completado.\n",
  "Alineaciones:", nrow(pazy_detallado), "\n",
  "Proteínas candidatas:", length(unique(pazy_detallado$protein_id)), "\n"
)
```

## B3. Ejecutar y revisar

``` r
# En RStudio, establecer el directorio correcto y ejecutar el script.
source("scripts/PAZy_visualizacion.R")
list.files("results/R", full.names = TRUE)
```

## B4. Interpretación

-   Los gráficos son descriptivos de alineaciones proteína--referencia.
-   Una proteína puede tener varias coincidencias con referencias
    distintas.
-   Identidad y cobertura deben interpretarse juntas y por alineación.
-   `qcov_percent` es cobertura de la proteína consulta, no de la
    referencia completa.
-   No inferir actividad de biodegradación ni ausencia de genes a partir
    de estas coincidencias.
-   No ejecutar NMDS, PERMANOVA ni diversidad alfa/beta con una sola
    muestra o con una tabla de alineaciones PAZy. Para `vegan` se
    requiere una matriz de abundancias de múltiples muestras y metadatos
    de diseño.

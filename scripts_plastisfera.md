# Scripts y comandos — Pipeline Plastisfera

Este archivo contiene únicamente comandos para instalar, descargar, procesar y analizar una muestra paired-end. Ejecuta los comandos en **Ubuntu/WSL2 o Linux**, no directamente en Git Bash.

## 1. Crear entorno

```bash
conda create -n plastisfera -c conda-forge -c bioconda \
  fastqc fastp megahit quast prodigal blast sra-tools seqkit -y
conda activate plastisfera
```

## 2. Crear estructura del proyecto

```bash
mkdir -p ~/plastisfera/{raw,clean,assembly,orfs,blast,logs,reports/fastqc,reports/fastp,databases}
cd ~/plastisfera
```

## 3. Script principal

Guarda lo siguiente como `scripts_plastisfera.sh`:

```bash
#!/usr/bin/env bash
set -Eeuo pipefail

THREADS=4
MODE="sra"

usage() {
  echo "Uso:"
  echo "  $0 SRR_ACCESSION [THREADS]"
  echo "  $0 --fastq R1.fastq.gz R2.fastq.gz SAMPLE [THREADS]"
  exit 1
}

if [[ $# -lt 1 ]]; then usage; fi

if [[ "$1" == "--fastq" ]]; then
  [[ $# -ge 4 ]] || usage
  MODE="fastq"
  R1_INPUT="$2"
  R2_INPUT="$3"
  SAMPLE="$4"
  THREADS="${5:-4}"
else
  ACCESSION="$1"
  SAMPLE="$1"
  THREADS="${2:-4}"
  [[ "$ACCESSION" =~ ^(SRR|ERR|DRR)[0-9]+$ ]] || {
    echo "ERROR: accession SRA no reconocido: $ACCESSION" >&2; exit 2;
  }
fi

ROOT="$(pwd)"
mkdir -p raw clean assembly orfs blast logs reports/fastqc reports/fastp

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*" | tee -a "logs/${SAMPLE}.pipeline.log"; }

if [[ "$MODE" == "sra" ]]; then
  log "Descargando $ACCESSION con SRA Toolkit"
  mkdir -p "raw/${SAMPLE}_sra_tmp"
  prefetch "$ACCESSION" --output-directory "raw/${SAMPLE}_sra_tmp" \
    2>&1 | tee -a "logs/${SAMPLE}.download.log"
  SRA_FILE="raw/${SAMPLE}_sra_tmp/${ACCESSION}/${ACCESSION}.sra"
  if [[ ! -s "$SRA_FILE" ]]; then
    SRA_FILE="$(find "raw/${SAMPLE}_sra_tmp" -name "${ACCESSION}.sra" -print -quit)"
  fi
  [[ -n "${SRA_FILE:-}" && -s "$SRA_FILE" ]] || {
    echo "ERROR: no se encontró el archivo SRA tras prefetch" >&2; exit 3;
  }
  fasterq-dump "$SRA_FILE" --split-files --threads "$THREADS" \
    --outdir "raw" --temp "raw/${SAMPLE}_sra_tmp/fasterq_tmp" \
    2>&1 | tee -a "logs/${SAMPLE}.download.log"
  R1="raw/${ACCESSION}_1.fastq"
  R2="raw/${ACCESSION}_2.fastq"
  [[ -s "$R1" && -s "$R2" ]] || {
    echo "ERROR: no se generaron dos FASTQ. Comprueba que el run sea paired-end." >&2; exit 4;
  }
else
  R1="$R1_INPUT"
  R2="$R2_INPUT"
  [[ -s "$R1" && -s "$R2" ]] || {
    echo "ERROR: no encuentro ambos FASTQ: $R1 y $R2" >&2; exit 5;
  }
fi

# Copiar/normalizar archivos de entrada a raw con nombres consistentes
if [[ "$MODE" == "sra" ]]; then
  R1_SOURCE="$R1"; R2_SOURCE="$R2"
else
  R1_SOURCE="$R1"; R2_SOURCE="$R2"
fi

# Descomprime a archivos temporales si los FASTQ están comprimidos; fastp acepta gzip directamente.
log "FastQC inicial"
fastqc -t "$THREADS" "$R1_SOURCE" "$R2_SOURCE" \
  -o reports/fastqc 2>&1 | tee -a "logs/${SAMPLE}.pipeline.log"

log "Filtrado y trimming con fastp"
fastp -i "$R1_SOURCE" -I "$R2_SOURCE" \
  -o "clean/${SAMPLE}_R1.clean.fastq.gz" \
  -O "clean/${SAMPLE}_R2.clean.fastq.gz" \
  --detect_adapter_for_pe --cut_front --cut_tail \
  --qualified_quality_phred 20 --unqualified_percent_limit 30 \
  --length_required 50 --thread "$THREADS" \
  -h "reports/fastp/${SAMPLE}.fastp.html" \
  -j "reports/fastp/${SAMPLE}.fastp.json" \
  2>&1 | tee -a "logs/${SAMPLE}.pipeline.log"

log "FastQC posterior"
fastqc -t "$THREADS" "clean/${SAMPLE}_R1.clean.fastq.gz" \
  "clean/${SAMPLE}_R2.clean.fastq.gz" \
  -o reports/fastqc 2>&1 | tee -a "logs/${SAMPLE}.pipeline.log"

log "Ensamblaje metagenómico con MEGAHIT"
megahit -1 "clean/${SAMPLE}_R1.clean.fastq.gz" \
  -2 "clean/${SAMPLE}_R2.clean.fastq.gz" \
  -t "$THREADS" -o "assembly/${SAMPLE}_megahit" \
  2>&1 | tee -a "logs/${SAMPLE}.megahit.log"

CONTIGS="assembly/${SAMPLE}_megahit/final.contigs.fa"
[[ -s "$CONTIGS" ]] || { echo "ERROR: MEGAHIT no generó final.contigs.fa" >&2; exit 6; }

log "Evaluación del ensamblaje con QUAST"
quast.py "$CONTIGS" -o "assembly/${SAMPLE}_quast" \
  -t "$THREADS" 2>&1 | tee -a "logs/${SAMPLE}.quast.log"

log "Predicción de ORFs con Prodigal (modo metagenómico)"
prodigal -i "$CONTIGS" -d "orfs/${SAMPLE}_genes.fna" \
  -a "orfs/${SAMPLE}_proteins.faa" \
  -o "orfs/${SAMPLE}_prodigal.gff" -f gff -p meta \
  2>&1 | tee -a "logs/${SAMPLE}.prodigal.log"

log "Comprobando base de datos BLAST de enzimas"
BLAST_DB="databases/enzimas_plastico_db"
if [[ -f "${BLAST_DB}.pin" || -f "${BLAST_DB}.pdb" || -f "${BLAST_DB}.phr" ]]; then
  log "Ejecutando BLASTP contra la base local"
  blastp -query "orfs/${SAMPLE}_proteins.faa" -db "$BLAST_DB" \
    -evalue 1e-5 -max_target_seqs 10 -num_threads "$THREADS" \
    -outfmt '6 qseqid sseqid pident length qlen slen evalue bitscore qcovs' \
    -out "blast/${SAMPLE}_blastp.tsv" \
    2>&1 | tee -a "logs/${SAMPLE}.blast.log"
else
  log "No existe ${BLAST_DB}. Se omite BLASTP."
  log "Para activarlo, coloca el FASTA proteico curado en databases/enzimas_plastico.faa y ejecuta:"
  log "makeblastdb -in databases/enzimas_plastico.faa -dbtype prot -parse_seqids -out ${BLAST_DB}"
fi

log "Pipeline finalizado. Revisa reports/, assembly/, orfs/ y blast/."
```

Activa permisos y ejecuta:

```bash
chmod +x scripts_plastisfera.sh
./scripts_plastisfera.sh SRR17813460 4
```

## 4. Descargar una corrida manualmente (opcional)

```bash
prefetch SRR17813460
fasterq-dump SRR17813460 --split-files --threads 4 --outdir raw
```

Si la corrida es paired-end, deben aparecer `raw/SRR17813460_1.fastq` y `raw/SRR17813460_2.fastq`.

## 5. Ejecutar con FASTQ locales

```bash
./scripts_plastisfera.sh --fastq \
  raw/muestra_R1.fastq.gz raw/muestra_R2.fastq.gz muestra 4
```

## 6. Crear base BLAST de proteínas candidatas

```bash
makeblastdb -in databases/enzimas_plastico.faa \
  -dbtype prot -parse_seqids -out databases/enzimas_plastico_db
```

Ejecutar BLASTP manualmente:

```bash
blastp -query orfs/SRR17813460_proteins.faa \
  -db databases/enzimas_plastico_db -evalue 1e-5 \
  -max_target_seqs 10 -num_threads 4 \
  -outfmt '6 qseqid sseqid pident length qlen slen evalue bitscore qcovs' \
  -out blast/SRR17813460_blastp.tsv
```

## 7. Inspección rápida de resultados

```bash
# Resumen de lecturas FASTQ
seqkit stats raw/*.fastq clean/*.fastq.gz

# Ver el resumen de QUAST
cat assembly/SRR17813460_quast/report.txt

# Número de ORFs predichos
grep -c '^>' orfs/SRR17813460_proteins.faa

# Primeros resultados BLASTP (si se generaron)
head blast/SRR17813460_blastp.tsv
```

## 8. Lanzar desde Git Bash (Windows)

Git Bash actúa solo como terminal de entrada a WSL. Ejecuta:

```bash
wsl -l -v
wsl -d Ubuntu -- bash -lc 'source ~/miniforge3/etc/profile.d/conda.sh && conda activate plastisfera && cd ~/plastisfera && ./scripts_plastisfera.sh SRR17813460 4'
```

Si Conda está en otra ubicación, cambia `~/miniforge3/etc/profile.d/conda.sh`. También puedes abrir Ubuntu desde el menú Inicio y ejecutar los comandos de las secciones anteriores.

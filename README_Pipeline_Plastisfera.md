# Pipeline de análisis metagenómico de la plastisfera (WSL2 y Linux)

## 1. Objetivo

Este pipeline permite procesar lecturas metagenómicas paired-end de comunidades microbianas asociadas a plástico (plastisfera) o muestras ambientales comparables. Incluye control de calidad, filtrado, ensamblaje, evaluación del ensamblaje, predicción de ORFs y búsqueda de homólogos mediante BLAST.

**Flujo general**

`SRA/FASTQ → FastQC → fastp → FastQC → MEGAHIT → QUAST → Prodigal → BLAST`

> **Aclaración importante:** MEGAHIT realiza el ensamblaje de novo. QUAST no ensambla; evalúa la calidad del ensamblaje (longitud, número de contigs, N50, L50, GC y otros indicadores).

## 2. Compatibilidad: WSL2, Linux y Git Bash

- **WSL2 (recomendado en Windows):** ejecutar todos los programas bioinformáticos dentro de Ubuntu/WSL2. Es Linux real y permite instalar herramientas de Bioconda.
- **Linux:** los mismos comandos funcionan en Ubuntu/Debian y distribuciones compatibles con Conda/Mamba.
- **Git Bash:** Git Bash no es el entorno para ejecutar directamente FastQC, fastp, MEGAHIT, QUAST, Prodigal o BLAST instalados en Linux. Úsalo para invocar WSL con `wsl` o abre directamente la terminal Ubuntu. Los archivos del proyecto deben estar dentro del sistema de archivos de WSL (por ejemplo `~/plastisfera`) para evitar lentitud y problemas de permisos.

Desde Git Bash de Windows:

```bash
wsl                         # abre la distribución Linux predeterminada
wsl -d Ubuntu               # si la distribución se llama Ubuntu
wsl -d Ubuntu -- bash -lc 'cd ~/plastisfera && bash scripts_plastisfera.sh SRR17813460'
```

Si tu distribución tiene otro nombre, consulta `wsl -l -v` en PowerShell o CMD.

## 3. Instalación del entorno

Dentro de Ubuntu/WSL2 o Linux, instala Miniforge/Mambaforge/Conda si aún no tienes Conda. Luego:

```bash
conda create -n plastisfera -c conda-forge -c bioconda \
  fastqc fastp megahit quast prodigal blast sra-tools seqkit -y
conda activate plastisfera
```

Comprueba las herramientas:

```bash
fastqc --version
fastp --version
megahit --version
quast.py --version
prodigal -v
blastp -version
fasterq-dump --version
```

## 4. Organización de carpetas

Crea una carpeta de proyecto en el home de WSL/Linux:

```bash
mkdir -p ~/plastisfera/{raw,clean,assembly,orfs,blast,logs,reports,databases}
cd ~/plastisfera
```

Guarda `scripts_plastisfera.sh` en esta carpeta. El script descargará la corrida SRA si recibe un accession `SRR...`, o aceptará dos FASTQ locales si se proporcionan sus rutas.

## 5. Datos para probar

### 5.1 Prueba técnica pequeña (Ecuador, pero NO plastisfera)

Una opción de prueba manejable es **SRR17813460**, aproximadamente 130.2 MB, paired-end Illumina, WGS/shotgun, asociado a una muestra de chicha de la comunidad Conambo, Amazonía ecuatoriana (BioProject **PRJNA800831**). Es adecuado para probar el flujo técnico shotgun, pero es microbioma asociado a chicha/muestra humana, **no** una muestra de plastisfera. Por tanto, no debe utilizarse para sacar conclusiones sobre microorganismos degradadores de plástico.

- Registro SRA: https://www.ncbi.nlm.nih.gov/sra/SRX13975378
- BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA800831
- Run: `SRR17813460`

Ejecuta la prueba con un límite de hilos moderado:

```bash
bash scripts_plastisfera.sh SRR17813460 4
```

### 5.2 ¿Existe una corrida de plastisfera de Ecuador en NCBI?

En la búsqueda realizada en NCBI no se identificó un BioProject/SRA que describa explícitamente secuenciación metagenómica de **plastisfera recolectada en Ecuador**. Por ello no sería correcto inventar o etiquetar una corrida como ecuatoriana/plastisfera.

Como conjunto ambiental ecuatoriano relacionado, pero **no plastisfera**, está el BioProject **PRJNA781406 (Vanishing Glaciers Project)**, con muestras de sedimentos y arroyos alimentados por glaciares de Ecuador. NCBI registra muestras de las cuencas de Chimborazo, Cotopaxi y Cayambe. Sin embargo, hay que revisar cada experimento: algunos registros visibles corresponden a amplicones 18S y no sirven para ensamblaje shotgun con MEGAHIT/Prodigal.

- BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA781406
- Ejemplo de corrida 18S (NO usar para este pipeline shotgun): https://www.ncbi.nlm.nih.gov/sra/SRX13162901
- BioSample de sedimento ecuatoriano derivado de metagenoma: https://www.ncbi.nlm.nih.gov/biosample/SAMN39315054

**Recomendación:** para probar el script usa SRR17813460. Para una investigación real de plastisfera ecuatoriana será necesario generar datos propios o localizar una corrida cuyo BioSample/metadata confirme plástico como sustrato y cuyo experimento sea shotgun WGS.

## 6. Cómo ejecutar

### Opción A: descargar desde SRA automáticamente

```bash
conda activate plastisfera
cd ~/plastisfera
bash scripts_plastisfera.sh SRR17813460 4
```

### Opción B: usar FASTQ que ya tienes

```bash
bash scripts_plastisfera.sh --fastq \
  raw/muestra_R1.fastq.gz raw/muestra_R2.fastq.gz muestra 4
```

### Desde Git Bash de Windows

Abre Git Bash y ejecuta (el nombre de la distribución puede variar):

```bash
wsl -d Ubuntu -- bash -lc 'conda activate plastisfera && cd ~/plastisfera && bash scripts_plastisfera.sh SRR17813460 4'
```

Si `conda activate` no funciona en un shell no interactivo, usa la ruta de inicialización de Conda en tu instalación, por ejemplo:

```bash
wsl -d Ubuntu -- bash -lc 'source ~/miniforge3/etc/profile.d/conda.sh && conda activate plastisfera && cd ~/plastisfera && bash scripts_plastisfera.sh SRR17813460 4'
```

Ajusta `~/miniforge3` si instalaste Miniconda/Anaconda en otra ruta.

## 7. Bases de datos para BLAST

BLAST requiere una base de referencia. Este pipeline no descarga automáticamente una base de datos de enzimas degradadoras de plástico, porque debe ser curada y documentada. Prepara un FASTA proteico de referencia, por ejemplo `databases/enzimas_plastico.faa`, con secuencias revisadas y metadatos (organismo, proteína, polímero, evidencia experimental y DOI).

Construye la base:

```bash
makeblastdb -in databases/enzimas_plastico.faa \
  -dbtype prot -parse_seqids \
  -out databases/enzimas_plastico_db
```

Después ejecuta BLASTP sobre los ORFs predichos:

```bash
blastp -query orfs/muestra_proteins.faa \
  -db databases/enzimas_plastico_db \
  -evalue 1e-5 -max_target_seqs 10 \
  -outfmt '6 qseqid sseqid pident length qlen slen evalue bitscore qcovs' \
  -num_threads 4 -out blast/muestra_blastp.tsv
```

El script ejecuta BLAST solo si existe `databases/enzimas_plastico_db`; si no existe, deja el ensamblaje y ORFs listos y muestra cómo crear la base. La detección de homología es evidencia preliminar, no prueba por sí sola degradación del polímero ni actividad enzimática.

## 8. Resultados esperados

| Carpeta | Contenido |
|---|---|
| `raw/` | FASTQ originales descargados o copiados |
| `clean/` | FASTQ filtrados por fastp |
| `reports/fastqc/` | Informes FastQC antes y después del filtrado |
| `reports/fastp/` | HTML y JSON de fastp |
| `assembly/` | Contigs ensamblados por MEGAHIT y reporte QUAST |
| `orfs/` | ORFs nucleotídicos y proteínas predichas por Prodigal |
| `blast/` | Resultados BLASTP, cuando hay base de referencia |
| `logs/` | Registro de descarga y ejecución |

## 9. Parámetros y límites de interpretación

- fastp usa calidad Phred 20, recorte de extremos y longitud mínima de 50 nt. Ajusta estos valores según la calidad y el diseño de secuenciación.
- MEGAHIT es un ensamblador metagenómico de novo. La calidad depende de profundidad, complejidad y cobertura; un único run pequeño puede producir un ensamblaje fragmentado.
- QUAST evalúa el ensamblaje; no lo mejora ni lo corrige.
- Prodigal se ejecuta en modo metagenómico (`-p meta`) sobre contigs, no sobre lecturas crudas.
- BLASTP compara proteínas predichas con la base curada. Revisa identidad, cobertura, longitud, dominios y residuos catalíticos.
- No se debe interpretar un hit BLAST como demostración de biodegradación. Para sostener esa afirmación se requieren evidencias adicionales (ensayos funcionales, expresión, metabolitos, pérdida de masa del polímero, etc.).
- El pipeline descrito es un flujo de análisis de una muestra. Las comparaciones entre tratamientos o sitios requieren réplicas biológicas y un diseño estadístico explícito.

## 10. Referencias técnicas y registros

- NCBI SRA: https://www.ncbi.nlm.nih.gov/sra/docs/sradownload/
- MEGAHIT: https://github.com/voutcn/megahit
- QUAST: https://quast.sourceforge.net/
- Prodigal: https://github.com/hyattpd/Prodigal
- BLAST+: https://blast.ncbi.nlm.nih.gov/doc/blast-help/
- SRR17813460 / PRJNA800831: https://www.ncbi.nlm.nih.gov/sra/SRX13975378
- PRJNA781406: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA781406

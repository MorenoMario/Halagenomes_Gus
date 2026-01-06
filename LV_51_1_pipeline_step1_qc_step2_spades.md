# LV_51_1 – Pipeline (Paso 1: QC/limpieza + Paso 2: Ensamblaje SPAdes por k-mer)

Este documento deja, como respaldo reproducible, los **dos primeros pasos** del análisis para la muestra **LV_51_1**:

1. **Control de calidad / limpieza (fastp)** generando *paired* y *unpaired* (equivalente conceptual al Trimmomatic que estabas usando).
2. **Ensamblaje con SPAdes** en modo **`--isolate`**, ejecutando **una corrida por k-mer** para obtener un `contigs.fasta` por k.

> **Directorio de trabajo**  
> `/media/mmorenos/disk3/014_gus/LV_51_1/LV_51_1`

---

## Paso 1 — Calidad / limpieza con fastp (paired + unpaired)

### Inputs
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_1.fq.gz`
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_2.fq.gz`

### Outputs esperados
- Paired:
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_1_clean.fq.gz`
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_2_clean.fq.gz`
- Unpaired:
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U1_clean.fq.gz`
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U2_clean.fq.gz`
- Reportes:
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2.fastp.html`
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2.fastp.json`
  - `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2.fastp.log`

### Script bash (fastp)
Guárdalo como `01_fastp_qc.sh` y ejecútalo con `bash 01_fastp_qc.sh`.

```bash
#!/usr/bin/env bash
set -euo pipefail

cd /media/mmorenos/disk3/014_gus/LV_51_1/LV_51_1

R1="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_1.fq.gz"
R2="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_2.fq.gz"

SAMPLE="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2"

OUT_R1="${SAMPLE}_1_clean.fq.gz"
OUT_R2="${SAMPLE}_2_clean.fq.gz"
OUT_U1="${SAMPLE}_U1_clean.fq.gz"
OUT_U2="${SAMPLE}_U2_clean.fq.gz"

HTML="${SAMPLE}.fastp.html"
JSON="${SAMPLE}.fastp.json"
LOG="${SAMPLE}.fastp.log"

# Nota: en algunos builds fastp usa como máximo 16 threads aunque se especifique más.
THREADS=16

fastp   -i "${R1}"   -I "${R2}"   -o "${OUT_R1}"   -O "${OUT_R2}"   --unpaired1 "${OUT_U1}"   --unpaired2 "${OUT_U2}"   --detect_adapter_for_pe   --cut_front --cut_front_window_size 1 --cut_front_mean_quality 3   --cut_tail  --cut_tail_window_size  1 --cut_tail_mean_quality  3   --cut_right --cut_right_window_size 4 --cut_right_mean_quality 15   --length_required 36   --thread "${THREADS}"   --html "${HTML}"   --json "${JSON}"   2> "${LOG}"
```

---

## Paso 2 — Ensamblaje con SPAdes `--isolate` (1 corrida por k-mer)

### Justificación breve
En tu instalación, SPAdes devuelve:

- Advertencia si no especificas modo: sugiere `--isolate`.
- Error si intentas `--isolate` junto a `--careful`.

Por lo tanto, este protocolo usa **`--isolate`** (sin `--careful`), y ejecuta **una corrida por k** para tener una carpeta/ensamble por k-mer.

### Inputs (salida de Paso 1)
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_1_clean.fq.gz`
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_2_clean.fq.gz`
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U1_clean.fq.gz`
- `LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U2_clean.fq.gz`

### Output
- Carpeta base: `./spades_by_kmer/`
- Por cada k-mer: `./spades_by_kmer/LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_k<k>/contigs.fasta`
- Logs por k: `./spades_by_kmer/LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_k<k>.log`

### Script bash (SPAdes por k-mer)
Guárdalo como `02_spades_isolate_by_kmer.sh` y ejecútalo con `bash 02_spades_isolate_by_kmer.sh`.

> **Nota**: este script concatena `U1` + `U2` en un solo archivo gzip (`U12`). La concatenación de `.gz` es válida (gzip permite streams concatenados).

```bash
#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="/media/mmorenos/disk3/014_gus/LV_51_1/LV_51_1"
cd "${BASE_DIR}"

R1="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_1_clean.fq.gz"
R2="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_2_clean.fq.gz"
U1="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U1_clean.fq.gz"
U2="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2_U2_clean.fq.gz"

# Ajusta si spades.py no está en tu PATH
SPADES="spades.py"

SAMPLE="LV_51_1_ZKDN250032715-1A_2333YFLT4_L2"
OUT_BASE="${BASE_DIR}/spades_by_kmer"
mkdir -p "${OUT_BASE}"

THREADS=20
MEM_GB=200

KMERS=(23 27 31 35 39 43 47 51 59 77 99 127)

# Checks
for f in "${R1}" "${R2}" "${U1}" "${U2}"; do
  [[ -s "${f}" ]] || { echo "ERROR: no encuentro o está vacío: ${BASE_DIR}/${f}" >&2; exit 1; }
done

command -v "${SPADES}" >/dev/null 2>&1 || {
  echo "ERROR: no encuentro '${SPADES}' en PATH. Edita SPADES con la ruta completa a spades.py" >&2
  exit 1
}

# Unir unpaired en un solo archivo (para --pe-s 1)
U12="${SAMPLE}_U12_clean.fq.gz"
if [[ ! -s "${U12}" ]]; then
  echo "==> Creando ${U12} (U1+U2)"
  cat "${U1}" "${U2}" > "${U12}"
fi

for k in "${KMERS[@]}"; do
  OUTDIR="${OUT_BASE}/${SAMPLE}_k${k}"
  LOG="${OUT_BASE}/${SAMPLE}_k${k}.log"

  echo "==> SPAdes --isolate k=${k}"
  rm -rf "${OUTDIR}"

  "${SPADES}"     --isolate     -k "${k}"     -1 "${R1}"     -2 "${R2}"     --pe-s 1 "${U12}"     -o "${OUTDIR}"     -t "${THREADS}"     -m "${MEM_GB}"     > "${LOG}" 2>&1

  if [[ -s "${OUTDIR}/contigs.fasta" ]]; then
    echo "    OK: ${OUTDIR}/contigs.fasta"
  else
    echo "    WARNING: sin contigs.fasta (revisa ${LOG})"
  fi
done

echo "==> Listo. Ensambles por k en: ${OUT_BASE}"
```

---

## Checklist rápido (post-run)
- Verificar outputs:
  - `ls -lh *clean.fq.gz`
  - `ls -lh spades_by_kmer/*/contigs.fasta | head`
- Identificar el “mejor k” (criterio a definir: tamaño total, N50, número de contigs, etc.) usando QUAST u otra métrica.

---

## Notas de reproducibilidad
- Registra versión de fastp y SPAdes:
  - `fastp --version`
  - `spades.py --version`
- Conserva `*.fastp.html`, `*.fastp.json`, y `spades_by_kmer/*.log` como evidencia de QC y ensamble.

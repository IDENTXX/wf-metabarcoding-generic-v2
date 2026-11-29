nextflow.enable.dsl=2

workflow {
  def db_catalog = [
    'oomycetes_cox'   : '/mnt/d/Epi2Me_Datenbanken/oomycetes_cox_ref.fasta',
    'Insekten_COI'    : '/mnt/d/Epi2Me_Datenbanken/Insekten_COI.fasta',
    'fusarium_tef'    : '/mnt/d/Epi2Me_Datenbanken/fusarium_TEF_ref.fasta',
    'Plant_psbA'      : '/mnt/d/Epi2Me_Datenbanken/Plant_psbA.fasta',
    'Plant_rpoC1'     : '/mnt/d/Epi2Me_Datenbanken/Plant_rpoC1.fasta',
    'Plant_atpF_atpH' : '/mnt/d/Epi2Me_Datenbanken/Plant_atpF_atpH.fasta',
    'Plant_MatK'      : '/mnt/d/Epi2Me_Datenbanken/Plant_MatK.fasta',
    'oomycetes_its'   : '/mnt/d/Epi2Me_Datenbanken/oomycetes_its_ref.fasta'
  ]

  def resolved_db_path = params.custom_db_path
  if (params.db_choice != 'custom_fasta') {
      resolved_db_path = db_catalog[params.db_choice]
  }

  if( !params.reads ) {
    log.info "Bitte Reads angeben."
    return
  }

  ch_samples = Channel
    .fromPath("${params.reads}/*/*.fastq.gz")
    .map { f -> tuple(f.parent.name, f) }
    .groupTuple()
    .map { sample, files -> tuple(sample, files.sort()) }

  merged    = MERGE_FASTQ(ch_samples)
  fasta     = QC_AND_FASTA(merged)
  clustered = CLUSTER_VSEARCH(fasta)
  kept      = FILTER_CLUSTERS(clustered)

  ref_fa    = Channel.fromPath(resolved_db_path).first()
  dbdir_ch  = MAKEBLASTDB(ref_fa)

  kept_with_db = kept.combine(dbdir_ch)
  blasted      = BLASTN(kept_with_db)
  tax          = JOIN_COUNTS_BLAST(blasted)

  tax_tables_list = tax.map { sample, taxfile, unclass_fa -> taxfile }.collect()
  unclass_fa_list = tax.map { sample, taxfile, unclass_fa -> unclass_fa }.collect()

  summary         = AGGREGATE_RESULTS(tax_tables_list)
  unclass_summary = COLLECT_UNCLASSIFIED(unclass_fa_list)
  REPORT_HTML(summary, unclass_summary)
}

process MERGE_FASTQ {
  tag "$sample"
  publishDir "${params.out_dir}/per_sample/${sample}/reads", mode: 'copy', overwrite: true
  input: tuple val(sample), path(reads)
  output: tuple val(sample), path("${sample}.fastq.gz")
  script: "cat ${reads.join(' ')} > ${sample}.fastq.gz"
}

process QC_AND_FASTA {
  tag "$sample"
  input: tuple val(sample), path(fq)
  output: tuple val(sample), path("${sample}.fasta")
  script:
  """
  seqkit seq -Q ${params.min_q} -m ${params.min_len} -M ${params.max_len} --threads ${task.cpus} ${fq} | seqkit fq2fa > ${sample}.fasta
  """
}

process CLUSTER_VSEARCH {
  tag "$sample"
  input: tuple val(sample), path(fa)
  output: tuple val(sample), path("${sample}.consensus.fasta")
  script:
  """
  if [ ! -s ${fa} ]; then
    touch ${sample}.consensus.fasta
    exit 0
  fi

  vsearch --derep_fulllength ${fa} \
    --sizeout \
    --relabel seq_ \
    --output ${sample}.derep.fasta

  vsearch --cluster_size ${sample}.derep.fasta \
    --id ${params.cluster_id} \
    --sizein \
    --sizeout \
    --strand both \
    --threads ${task.cpus} \
    --consout ${sample}.consensus.fasta
  """
}

process FILTER_CLUSTERS {
  tag "$sample"
  publishDir "${params.out_dir}/per_sample/${sample}", mode: 'copy', overwrite: true
  input: tuple val(sample), path(consensus)
  output: tuple val(sample), path("${sample}.cluster_counts.tsv"), path("${sample}.consensus.kept.fasta")
  script:
  """
  if [ ! -s ${consensus} ]; then
    touch ${sample}.cluster_counts.tsv ${sample}.consensus.kept.fasta
    exit 0
  fi

  vsearch --sortbysize ${consensus} \
    --minsize ${params.min_cluster_size} \
    --output ${sample}.consensus.kept.fasta

  python - << 'PY'
import re

with open("${sample}.consensus.kept.fasta") as fa, open("${sample}.cluster_counts.tsv", "w") as out:
    for line in fa:
        if line.startswith(">"):
            header = line[1:].strip().split()[0]
            m = re.search(r'size=(\\d+)', header)
            size = m.group(1) if m else "1"
            out.write(f"{header}\\t{size}\\n")
PY
  """
}

process MAKEBLASTDB {
  input: path(db_fasta)
  output: path("blastdb")
  script:
  """
  mkdir -p blastdb
  cp ${db_fasta} blastdb/db.fasta
  makeblastdb -in blastdb/db.fasta -dbtype nucl -out blastdb/generic_db
  """
}

process BLASTN {
  tag "$sample"
  input: tuple val(sample), path(counts), path(consensus_fa), path(dbdir)
  output: tuple val(sample), path(counts), path(consensus_fa), path("${sample}.blast.tsv")
  script:
  """
  if [ ! -s ${consensus_fa} ]; then
    touch ${sample}.blast.tsv
    exit 0
  fi

  blastn -query ${consensus_fa} \
    -db ${dbdir}/generic_db \
    -max_target_seqs 5 \
    -num_threads ${task.cpus} \
    -outfmt "6 qseqid sseqid pident length qlen bitscore evalue qcovs stitle" > ${sample}.blast.tsv
  """
}

process JOIN_COUNTS_BLAST {
  tag "$sample"
  publishDir "${params.out_dir}/per_sample/${sample}", mode: 'copy', overwrite: true
  input: tuple val(sample), path(counts_tsv), path(consensus_fa), path(blast_tsv)
  output: tuple val(sample), path("${sample}.taxonomy.tsv"), path("${sample}.unclassified.fasta")
  script:
  """
  python - << 'PY'
import csv

min_id = float("${params.min_identity}")
min_cov = float("${params.min_coverage}")
sample_name = "${sample}"
hits = {}

try:
    with open("${blast_tsv}") as f:
        reader = csv.reader(f, delimiter='\\t')
        for row in reader:
            if not row: continue
            qid = row[0]
            if qid in hits: continue
            if float(row[2]) < min_id or float(row[7]) < min_cov: continue
            stitle = row[8] if len(row) > 8 else 'NA'
            hits[qid] = {'sseqid': row[1], 'pident': row[2], 'qcovs': row[7], 'stitle': stitle}
except Exception:
    pass

unclassified_counts = {}
with open("${sample}.taxonomy.tsv", 'w') as out:
    out.write("cluster_id\\tread_count\\tbest_sseqid\\tpident\\tqcovs\\tbest_hit_title\\n")
    with open("${counts_tsv}") as f:
        reader = csv.reader(f, delimiter='\\t')
        for row in reader:
            if not row: continue
            cid, cnt = row[0], row[1]
            h = hits.get(cid, {'sseqid':'NA', 'pident':'0', 'qcovs':'0', 'stitle':'Unclassified'})
            if h['stitle'] == 'Unclassified':
                unclassified_counts[cid] = cnt
            out.write(f"{cid}\\t{cnt}\\t{h['sseqid']}\\t{h['pident']}\\t{h['qcovs']}\\t{h['stitle']}\\n")

with open("${sample}.unclassified.fasta", 'w') as uout:
    if unclassified_counts:
        write_seq = False
        with open("${consensus_fa}") as fa:
            for line in fa:
                if line.startswith(">"):
                    cid = line[1:].strip().split()[0]
                    if cid in unclassified_counts:
                        cnt = unclassified_counts[cid]
                        uout.write(f">{sample_name}|{cid};size={cnt}\\n")
                        write_seq = True
                    else:
                        write_seq = False
                elif write_seq:
                    uout.write(line)
PY
  """
}

process AGGREGATE_RESULTS {
  publishDir "${params.out_dir}/summary", mode: 'copy', overwrite: true
  input: path(tables)
  output: tuple path("wf-metagenomics-counts-species.csv"), path("abundance_matrix.csv")
  script:
  """
  printf "sample\\tcluster_id\\tread_count\\tbest_sseqid\\tpident\\tqcovs\\tbest_hit_title\\n" > raw_combined.tsv
  for f in ${tables}; do
    fname=\$(basename \$f)
    s=\${fname%%.taxonomy.tsv}
    awk -v s=\$s 'NR>1{print s"\\t"\$0}' \$f >> raw_combined.tsv
  done

  python - << 'PY'
import csv
import re

data, all_samples, all_species = {}, set(), set()

def clean_name(raw_title):
    if "Unclassified" in raw_title: return "Unclassified"
    raw_title = raw_title.replace(',', ' ').replace(';', ' ').replace('UNVERIFIED:', '').strip()
    parts = raw_title.split()
    while parts and (any(char.isdigit() for char in parts[0]) or parts[0].count('.') > 0):
        parts.pop(0)
    if not parts: return "Unknown"
    cleaned_title = " ".join(parts)
    match = re.search(r'^([A-Z][a-z]+\\s+[a-z0-9\\-]+(\\s+(f\\.\\s*sp\\.|f\\.sp\\.|var\\.|subsp\\.|f\\.)\\s+[a-z0-9\\-]+)?)', cleaned_title)
    if match:
        return match.group(1).strip()
    return f"{parts[0]} {parts[1]}" if len(parts) >= 2 else parts[0]

with open('raw_combined.tsv', 'r') as f:
    for row in csv.DictReader(f, delimiter='\\t'):
        sp = clean_name(row['best_hit_title'])
        sa = row['sample']
        all_samples.add(sa)
        all_species.add(sp)
        if sp not in data: data[sp] = {}
        data[sp][sa] = data[sp].get(sa, 0) + int(row['read_count'] if row['read_count'].isdigit() else 0)

sorted_samples = sorted(list(all_samples))
sorted_species = sorted(list(all_species))

with open('wf-metagenomics-counts-species.csv', 'w') as out:
    header = ['species'] + sorted_samples + ['total', 'superkingdom', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'tax']
    out.write(','.join(header) + '\\n')
    for sp in sorted_species:
        total = sum(data[sp].values())
        genus = sp.split()[0] if sp != "Unclassified" else "NA"
        row = [sp] + [str(data[sp].get(sa, 0)) for sa in sorted_samples] + [str(total), "NA","NA","NA","NA","NA","NA", genus, f"NA;NA;NA;NA;NA;NA;{genus};{sp}"]
        out.write(','.join(row) + '\\n')

with open('abundance_matrix.csv', 'w') as out:
    out.write(','.join(['species'] + sorted_samples) + '\\n')
    for sp in sorted_species:
        out.write(','.join([sp] + [str(data[sp].get(sa, 0)) for sa in sorted_samples]) + '\\n')
PY
  """
}

process COLLECT_UNCLASSIFIED {
  publishDir "${params.out_dir}/summary", mode: 'copy', overwrite: true
  input: path(unclass_fastas)
  output: tuple path("unclassified_top_clusters.fasta"), path("unclassified_summary.tsv")
  script:
  """
  cat ${unclass_fastas} > all_unclassified.fasta

  if [ ! -s all_unclassified.fasta ]; then
    touch unclassified_top_clusters.fasta
    printf "cluster_id\\ttotal_reads\\tsamples_present\\tread_distribution\\n" > unclassified_summary.tsv
    exit 0
  fi

  vsearch --cluster_size all_unclassified.fasta \
    --id ${params.cluster_id} \
    --sizein \
    --sizeout \
    --strand both \
    --threads ${task.cpus} \
    --uc global_unclassified.uc \
    --consout global_unclassified_cons.fasta

  python - << 'PY'
import re

min_reads = int("${params.min_unclassified_reads}")

def norm_id(label):
    s = re.sub(r'^centroid=', '', label.strip().split()[0])
    s = re.sub(r';(seqs|size)=\\d+.*', '', s)
    return s

# 1. Zuordnung der einzelnen Sample-Cluster zu den globalen Clustern aus .uc lesen
clusters = {}
with open("global_unclassified.uc") as uc:
    for line in uc:
        parts = line.rstrip("\\n").split("\\t")
        rtype = parts[0]
        if rtype not in ("S", "H"):
            continue
        cl_idx = int(parts[1])
        qlabel = parts[8]
        sample = qlabel.split("|")[0]
        m = re.search(r'size=(\\d+)', qlabel)
        size = int(m.group(1)) if m else 1

        if cl_idx not in clusters:
            clusters[cl_idx] = {"seed": None, "total": 0, "samples": {}}
        if rtype == "S":
            clusters[cl_idx]["seed"] = norm_id(qlabel)
        clusters[cl_idx]["total"] += size
        clusters[cl_idx]["samples"][sample] = clusters[cl_idx]["samples"].get(sample, 0) + size

# 2. Consensus-Sequenzen aus global_unclassified_cons.fasta einlesen
seqs = {}
curr_seed = None
with open("global_unclassified_cons.fasta") as fa:
    for line in fa:
        if line.startswith(">"):
            curr_seed = norm_id(line[1:])
            seqs[curr_seed] = []
        elif curr_seed:
            seqs[curr_seed].append(line.strip())

# 3. Nach Gesamt-Readzahl absteigend sortieren und nach min_unclassified_reads filtern
sorted_cls = sorted(
    [c for c in clusters.values() if c["total"] >= min_reads],
    key=lambda x: x["total"],
    reverse=True
)

with open("unclassified_top_clusters.fasta", "w") as out_fa, open("unclassified_summary.tsv", "w") as out_tsv:
    out_tsv.write("cluster_id\\ttotal_reads\\tsamples_present\\tread_distribution\\n")
    for idx, cl in enumerate(sorted_cls, start=1):
        cid = f"unclassified_{idx}"
        sorted_samples = sorted(cl["samples"].items(), key=lambda x: x[1], reverse=True)
        dist_fasta = ",".join([f"{s}:{n}" for s, n in sorted_samples])
        dist_tsv = "; ".join([f"{s}:{n}" for s, n in sorted_samples])
        seq_str = "".join(seqs.get(cl["seed"], []))

        out_tsv.write(f"{cid}\\t{cl['total']}\\t{len(sorted_samples)}\\t{dist_tsv}\\n")
        if seq_str:
            out_fa.write(f">{cid};total_reads={cl['total']};samples={dist_fasta}\\n{seq_str}\\n")
PY
  """
}

process REPORT_HTML {
  publishDir "${params.out_dir}", mode: 'copy', overwrite: true
  input:
    tuple path(metagenomics_csv), path(matrix_csv)
    tuple path(unclass_fa), path(unclass_tsv)
  output: path("wf-metabarcoding-report.html")
  script:
  """
  python - << 'PY'
from pathlib import Path
html = f'''<!doctype html><html><head><meta charset="utf-8"/><title>Metabarcoding Report</title>
<style>body{{font-family:sans-serif;margin:30px;}}.box{{border:1px solid #ddd;padding:20px;background:#fafafa;}}a{{color:#0366d6;text-decoration:none;font-weight:bold;}}</style>
</head><body><h1>Generic Metabarcoding Report</h1><div class="box"><h3>Ergebnisse</h3><ul>
<li><a href="summary/{Path("${metagenomics_csv}").name}" target="_blank">Metagenomics Counts</a></li>
<li><a href="summary/{Path("${matrix_csv}").name}" target="_blank">Abundance Matrix</a></li>
<li><a href="summary/{Path("${unclass_tsv}").name}" target="_blank">Unclassified Summary (TSV)</a></li>
<li><a href="summary/{Path("${unclass_fa}").name}" target="_blank">Unclassified Top Clusters (FASTA für BOLD/BLAST)</a></li>
</ul></div></body></html>'''
with open("wf-metabarcoding-report.html", "w", encoding="utf-8") as f: f.write(html)
PY
  """
}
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

  merged         = MERGE_FASTQ(ch_samples)
  qc_out         = QC_AND_FASTA(merged)
  fasta          = qc_out.map { sample, fa, qc -> tuple(sample, fa) }
  qc_counts_list = qc_out.map { sample, fa, qc -> qc }.collect()

  clustered = CLUSTER_VSEARCH(fasta)
  kept      = FILTER_CLUSTERS(clustered)

  ref_fa    = Channel.fromPath(resolved_db_path).first()
  mkdb_out  = MAKEBLASTDB(ref_fa)
  dbdir_ch  = mkdb_out.map { dbdir, info -> dbdir }
  dbinfo_ch = mkdb_out.map { dbdir, info -> info }

  kept_with_db = kept.combine(dbdir_ch)
  blasted      = BLASTN(kept_with_db)
  tax          = JOIN_COUNTS_BLAST(blasted)

  tax_tables_list = tax.map { sample, taxfile, unclass_fa -> taxfile }.collect()
  unclass_fa_list = tax.map { sample, taxfile, unclass_fa -> unclass_fa }.collect()

  summary         = AGGREGATE_RESULTS(tax_tables_list, qc_counts_list)
  unclass_summary = COLLECT_UNCLASSIFIED(unclass_fa_list)
  REPORT_HTML(summary, unclass_summary, dbinfo_ch)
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
  output: tuple val(sample), path("${sample}.fasta"), path("${sample}.qc_counts.tsv")
  script:
  """
  seqkit seq -Q ${params.min_q} -m ${params.min_len} -M ${params.max_len} --threads ${task.cpus} ${fq} | seqkit fq2fa > ${sample}.fasta
  raw_reads=\$(gzip -dc ${fq} | awk 'END{print int(NR/4)}')
  qc_reads=\$(awk '/^>/{c++} END{print c+0}' ${sample}.fasta)
  printf "sample\\traw_reads\\tqc_reads\\n${sample}\\t\${raw_reads}\\t\${qc_reads}\\n" > ${sample}.qc_counts.tsv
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
  output: tuple path("blastdb"), path("db_info.tsv")
  script:
  """
  mkdir -p blastdb
  cp ${db_fasta} blastdb/db.fasta
  makeblastdb -in blastdb/db.fasta -dbtype nucl -out blastdb/generic_db
  seq_count=\$(awk '/^>/{c++} END{print c+0}' blastdb/db.fasta)
  db_mtime=\$(date -r ${db_fasta} "+%Y-%m-%d %H:%M" 2>/dev/null || echo "NA")
  printf "db_file\\tseq_count\\tlast_modified\\n${db_fasta.name}\\t\${seq_count}\\t\${db_mtime}\\n" > db_info.tsv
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
import re

min_id = float("${params.min_identity}")
min_cov = float("${params.min_coverage}")
ambig_delta = float("${params.ambiguity_delta}")
sample_name = "${sample}"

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

hits = {}

try:
    with open("${blast_tsv}") as f:
        reader = csv.reader(f, delimiter='\\t')
        for row in reader:
            if not row or len(row) < 8:
                continue
            qid = row[0]
            pident_val = float(row[2])
            qlen_val = row[4]
            qcovs_val = float(row[7])
            if pident_val < min_id or qcovs_val < min_cov:
                continue
            stitle = row[8] if len(row) > 8 else 'NA'
            sp_name = clean_name(stitle)

            if qid not in hits:
                hits[qid] = {
                    'sseqid': row[1],
                    'pident': row[2],
                    'pident_val': pident_val,
                    'qcovs': row[7],
                    'qlen': qlen_val,
                    'stitle': stitle,
                    'species': sp_name,
                    'ambig': ''
                }
            elif not hits[qid]['ambig']:
                if sp_name != hits[qid]['species'] and sp_name not in ('Unknown', 'Unclassified'):
                    if (hits[qid]['pident_val'] - pident_val) <= ambig_delta:
                        pid_de = f"{pident_val:.2f}".replace('.', ',')
                        hits[qid]['ambig'] = f"{sp_name} ({pid_de}%)"
except Exception:
    pass

unclassified_counts = {}
with open("${sample}.taxonomy.tsv", 'w') as out:
    out.write("cluster_id\\tread_count\\tbest_sseqid\\tpident\\tqcovs\\tqlen\\tbest_hit_title\\tambiguity_warning\\n")
    with open("${counts_tsv}") as f:
        reader = csv.reader(f, delimiter='\\t')
        for row in reader:
            if not row: continue
            cid, cnt = row[0], row[1]
            h = hits.get(cid, {'sseqid':'NA', 'pident':'0', 'qcovs':'0', 'qlen':'0', 'stitle':'Unclassified', 'ambig':''})
            if h['stitle'] == 'Unclassified':
                unclassified_counts[cid] = cnt
            out.write(f"{cid}\\t{cnt}\\t{h['sseqid']}\\t{h['pident']}\\t{h['qcovs']}\\t{h['qlen']}\\t{h['stitle']}\\t{h['ambig']}\\n")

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
  input:
    path(tables)
    path(qc_files)
  output:
    tuple path("wf-metagenomics-counts-species.csv"), path("abundance_matrix.csv"), path("homology_summary.csv"), path("run_qc_stats.csv")
  script:
  """
  printf "sample\\tcluster_id\\tread_count\\tbest_sseqid\\tpident\\tqcovs\\tqlen\\tbest_hit_title\\tambiguity_warning\\n" > raw_combined.tsv
  for f in ${tables}; do
    fname=\$(basename \$f)
    s=\${fname%%.taxonomy.tsv}
    awk -v s=\$s 'NR>1{print s"\\t"\$0}' \$f >> raw_combined.tsv
  done

  printf "sample\\traw_reads\\tqc_reads\\n" > qc_combined.tsv
  for q in ${qc_files}; do
    awk 'NR>1{print \$0}' \$q >> qc_combined.tsv
  done

  python - << 'PY'
import csv
import re

data, all_samples, all_species = {}, set(), set()
hom = {}
sample_stats = {}
qc_map = {}

def de_num(val, decimals=2):
    return f"{val:.{decimals}f}".replace('.', ',')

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

with open('qc_combined.tsv', 'r') as f:
    for row in csv.DictReader(f, delimiter='\\t'):
        sa = row['sample']
        all_samples.add(sa)
        qc_map[sa] = {
            'raw': int(row['raw_reads']) if row['raw_reads'].isdigit() else 0,
            'qc': int(row['qc_reads']) if row['qc_reads'].isdigit() else 0
        }

with open('raw_combined.tsv', 'r') as f:
    for row in csv.DictReader(f, delimiter='\\t'):
        sp = clean_name(row['best_hit_title'])
        sa = row['sample']
        rc = int(row['read_count']) if row['read_count'].isdigit() else 0
        pident = float(row['pident']) if row['pident'] else 0.0
        qcovs = float(row['qcovs']) if row['qcovs'] else 0.0
        qlen = int(row['qlen']) if row.get('qlen', '').isdigit() else 0
        ambig = (row.get('ambiguity_warning') or '').strip()

        all_samples.add(sa)
        all_species.add(sp)
        if sp not in data: data[sp] = {}
        data[sp][sa] = data[sp].get(sa, 0) + rc

        if sa not in sample_stats:
            sample_stats[sa] = {'clustered': 0, 'classified': 0, 'unclassified': 0}
        sample_stats[sa]['clustered'] += rc
        if sp == "Unclassified":
            sample_stats[sa]['unclassified'] += rc
        else:
            sample_stats[sa]['classified'] += rc
            key = (sa, sp)
            if key not in hom:
                hom[key] = {
                    'reads': 0,
                    'clusters': 0,
                    'pident_sum': 0.0,
                    'qcovs_sum': 0.0,
                    'qlen_sum': 0.0,
                    'pident_min': pident,
                    'pident_max': pident,
                    'top_rc': -1,
                    'best_sseqid': row['best_sseqid'],
                    'best_hit_title': row['best_hit_title'],
                    'ambigs': {}
                }
            h = hom[key]
            h['reads'] += rc
            h['clusters'] += 1
            h['pident_sum'] += pident * rc
            h['qcovs_sum'] += qcovs * rc
            h['qlen_sum'] += qlen * rc
            if pident < h['pident_min']: h['pident_min'] = pident
            if pident > h['pident_max']: h['pident_max'] = pident
            if rc > h['top_rc']:
                h['top_rc'] = rc
                h['best_sseqid'] = row['best_sseqid']
                h['best_hit_title'] = row['best_hit_title']
            if ambig:
                m_amb = re.match(r'^(.+?)\\s*\\(([0-9.,]+)%\\)', ambig)
                if m_amb:
                    a_sp = m_amb.group(1).strip()
                    a_val = float(m_amb.group(2).replace(',', '.'))
                    if a_val > h['ambigs'].get(a_sp, -1.0):
                        h['ambigs'][a_sp] = a_val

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

with open('homology_summary.csv', 'w', encoding='utf-8-sig', newline='') as out:
    writer = csv.writer(out, delimiter=';')
    writer.writerow(['sample', 'species', 'total_reads', 'clusters', 'avg_len_bp', 'pident_weighted', 'pident_min', 'pident_max', 'qcovs_weighted', 'best_sseqid', 'best_hit_title', 'ambiguity_warning'])
    sorted_hom = sorted(hom.items(), key=lambda kv: (kv[0][0], -kv[1]['reads']))
    for (sa, sp), h in sorted_hom:
        w_pid = (h['pident_sum'] / h['reads']) if h['reads'] > 0 else 0.0
        w_cov = (h['qcovs_sum'] / h['reads']) if h['reads'] > 0 else 0.0
        w_len = int(round(h['qlen_sum'] / h['reads'])) if h['reads'] > 0 else 0
        if h['ambigs']:
            ambig_str = " | ".join([f"{k} (max. {de_num(v, 2)}%)" for k, v in sorted(h['ambigs'].items(), key=lambda x: -x[1])])
        else:
            ambig_str = "OK"
        writer.writerow([
            sa, sp, h['reads'], h['clusters'], w_len,
            de_num(w_pid, 2), de_num(h['pident_min'], 2), de_num(h['pident_max'], 2), de_num(w_cov, 1),
            h['best_sseqid'], h['best_hit_title'], ambig_str
        ])

with open('run_qc_stats.csv', 'w', encoding='utf-8-sig', newline='') as out:
    writer = csv.writer(out, delimiter=';')
    writer.writerow(['sample', 'raw_reads', 'qc_reads', 'qc_pass_pct', 'clustered_reads', 'classified_reads', 'unclassified_reads', 'classified_pct', 'unclassified_pct'])
    for sa in sorted_samples:
        raw_r = qc_map.get(sa, {}).get('raw', 0)
        qc_r = qc_map.get(sa, {}).get('qc', 0)
        qc_pct = (qc_r / raw_r * 100.0) if raw_r > 0 else 0.0
        st = sample_stats.get(sa, {'clustered': 0, 'classified': 0, 'unclassified': 0})
        cl_r = st['clustered']
        cls_r = st['classified']
        unc_r = st['unclassified']
        cls_pct = (cls_r / cl_r * 100.0) if cl_r > 0 else 0.0
        unc_pct = (unc_r / cl_r * 100.0) if cl_r > 0 else 0.0
        writer.writerow([
            sa, raw_r, qc_r, de_num(qc_pct, 1), cl_r, cls_r, unc_r, de_num(cls_pct, 1), de_num(unc_pct, 1)
        ])
PY
  """
}

process COLLECT_UNCLASSIFIED {
  publishDir "${params.out_dir}/summary", mode: 'copy', overwrite: true
  input: path(unclass_fastas)
  output: tuple path("unclassified_top_clusters.fasta"), path("unclassified_summary.csv")
  script:
  """
  cat ${unclass_fastas} > all_unclassified.fasta

  if [ ! -s all_unclassified.fasta ]; then
    touch unclassified_top_clusters.fasta
    printf "\\xef\\xbb\\xbfcluster_id;total_reads;samples_present;read_distribution\\n" > unclassified_summary.csv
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
import csv
import re

min_reads = int("${params.min_unclassified_reads}")

def norm_id(label):
    s = re.sub(r'^centroid=', '', label.strip().split()[0])
    s = re.sub(r';(seqs|size)=\\d+.*', '', s)
    return s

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

seqs = {}
curr_seed = None
with open("global_unclassified_cons.fasta") as fa:
    for line in fa:
        if line.startswith(">"):
            curr_seed = norm_id(line[1:])
            seqs[curr_seed] = []
        elif curr_seed:
            seqs[curr_seed].append(line.strip())

sorted_cls = sorted(
    [c for c in clusters.values() if c["total"] >= min_reads],
    key=lambda x: x["total"],
    reverse=True
)

with open("unclassified_top_clusters.fasta", "w") as out_fa, open("unclassified_summary.csv", "w", encoding="utf-8-sig", newline="") as out_csv:
    writer = csv.writer(out_csv, delimiter=';')
    writer.writerow(['cluster_id', 'total_reads', 'samples_present', 'read_distribution'])
    for idx, cl in enumerate(sorted_cls, start=1):
        cid = f"unclassified_{idx}"
        sorted_samples = sorted(cl["samples"].items(), key=lambda x: x[1], reverse=True)
        dist_fasta = ",".join([f"{s}:{n}" for s, n in sorted_samples])
        dist_csv = ", ".join([f"{s}:{n}" for s, n in sorted_samples])
        seq_str = "".join(seqs.get(cl["seed"], []))

        writer.writerow([cid, cl['total'], len(sorted_samples), dist_csv])
        if seq_str:
            out_fa.write(f">{cid};total_reads={cl['total']};samples={dist_fasta}\\n{seq_str}\\n")
PY
  """
}

process REPORT_HTML {
  publishDir "${params.out_dir}", mode: 'copy', overwrite: true
  input:
    tuple path(metagenomics_csv), path(matrix_csv), path(homology_csv), path(qc_csv)
    tuple path(unclass_fa), path(unclass_csv)
    path(db_info_tsv)
  output: path("wf-metabarcoding-report.html")
  script:
  """
  python - << 'PY'
import csv
from pathlib import Path

db_file, db_seqs, db_mtime = "NA", "NA", "NA"
try:
    with open("${db_info_tsv}") as f:
        rows = list(csv.DictReader(f, delimiter='\\t'))
        if rows:
            db_file = rows[0].get('db_file', 'NA')
            db_seqs = rows[0].get('seq_count', 'NA')
            db_mtime = rows[0].get('last_modified', 'NA')
except Exception:
    pass

html = f'''<!doctype html><html><head><meta charset="utf-8"/><title>Metabarcoding Report</title>
<style>
body{{font-family:sans-serif;margin:30px;color:#222;}}
.box{{border:1px solid #ddd;padding:20px;background:#fafafa;margin-bottom:20px;border-radius:4px;}}
.meta{{font-size:0.92em;color:#444;}}
a{{color:#0366d6;text-decoration:none;font-weight:bold;}}
li{{margin-bottom:6px;}}
</style>
</head><body>
<h1>Generic Metabarcoding Report (v1.3.0)</h1>
<div class="box meta">
  <strong>Verwendete Referenzdatenbank:</strong> {db_file} &nbsp;|&nbsp;
  <strong>Sequenzen:</strong> {db_seqs} &nbsp;|&nbsp;
  <strong>Stand:</strong> {db_mtime}
</div>
<div class="box"><h3>Ergebnisse</h3><ul>
<li><a href="summary/{Path("${metagenomics_csv}").name}" target="_blank">Metagenomics Counts (CSV)</a></li>
<li><a href="summary/{Path("${matrix_csv}").name}" target="_blank">Abundance Matrix (CSV)</a></li>
<li><a href="summary/{Path("${homology_csv}").name}" target="_blank">Homology &amp; Database Summary inkl. Ambiguitäts-Check (CSV)</a></li>
<li><a href="summary/{Path("${qc_csv}").name}" target="_blank">Run QC Statistics (CSV)</a></li>
<li><a href="summary/{Path("${unclass_csv}").name}" target="_blank">Unclassified Summary (CSV)</a></li>
<li><a href="summary/{Path("${unclass_fa}").name}" target="_blank">Unclassified Top Clusters (FASTA für BOLD/BLAST)</a></li>
</ul></div></body></html>'''
with open("wf-metabarcoding-report.html", "w", encoding="utf-8") as f: f.write(html)
PY
  """
}
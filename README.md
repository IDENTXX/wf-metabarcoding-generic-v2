# wf-metabarcoding-generic-v2

Ein Nextflow-basierter Metabarcoding-Workflow für **EPI2ME Desktop** zur molekularen Artbestimmung aus Oxford Nanopore Technologies (ONT) Amplicon-Sequenzierdaten (optimiert für Dorado **SUP v5.2.0** sowie die Nutzung unter Windows 11 mit WSL2 und Docker Desktop).

## Features

* **SUP-optimierte Qualitätskontrolle & Clustering:**
  * Vorfilterung der Reads nach Q-Score (`min_q`, Standard `15`) und Amplicon-Länge (`min_len` `150` bis `max_len` `1000` bp) mittels `seqkit`.
  * Dereplizierung und De-novo-Clustering bei `97 %` Identität (`cluster_id = 0.97`) sowie zuverlässiger Ausschluss von Einzelartefakten unterhalb von `min_cluster_size = 3` mittels `vsearch`.
* **8 integrierte Referenzdatenbanken (+ Custom FASTA):**
  * Direkte Auswahl im EPI2ME-Dropdown für Insekten, Pilze, Oomyceten und Pflanzen sowie Einbindung eigener FASTA-Dateien über `custom_fasta`.
* **Intelligente Taxonomie & Ambiguitäts-Check:**
  * Strenge lokale `BLASTN`-Klassifikation (`min_identity = 97 %`, `min_coverage = 80 %`) mit automatischer Bereinigung von GenBank-Accession-Nummern und Erhalt taxonomischer Zusätze (z. B. *f. sp.*, *var.*, *subsp.*).
  * Automatischer Abgleich der Top-Treffer auf konkurrierende Arten innerhalb von `ambiguity_delta = 0.5 %` (`ambiguity_warning`) zur Erkennung von Artkomplexen und fehlerhaften Datenbankeinträgen.
* **Automatisierter `Unclassified`-Export:**
  * Probenübergreifendes Clustering nicht klassifizierter Reads und Export der Top-Consensus-Sequenzen als FASTA (`unclassified_top_clusters.fasta`) für den direkten Abgleich in **BOLD Systems** oder **NCBI BLAST**.
* **Excel-fertige Auswertungen & QM-Dokumentation:**
  * Direkter Export deutscher CSV-Tabellen (`;` Trennzeichen, `,` Dezimalzeichen, UTF-8-BOM) sowie automatische Protokollierung von Datenbankname, Sequenzanzahl und Stand im HTML-Report.
* **Hybrider Container-Modus:**
  * Dateioperationen laufen lokal (WSL2), Bioinformatik-Tools laufen in reproduzierbaren Docker-Containern (`identxx/fusarium-toolbox:v1.0`, `ncbi/blast:2.16.0`).

## Voraussetzungen

* **Docker Desktop:** Version 4.62.0 oder neuer (mit aktivierter WSL2-Integration)
* **EPI2ME Desktop:** Nextflow `>= 23.04.2` zur grafischen Ausführung des Workflows
* **Speicherort der Datenbanken:** Unter `D:\Epi2Me_Datenbanken\` (WSL-Pfad: `/mnt/d/Epi2Me_Datenbanken/`)

## Installation & Setup

1. **Workflow in EPI2ME Desktop importieren:**
   * In EPI2ME Desktop unter **Workflows** → **Import workflow** die Repository-URL `https://github.com/IDENTXX/wf-metabarcoding-generic-v2` einfügen (alternativ das Repository in den lokalen EPI2ME-Workflow-Ordner klonen).
2. **Referenzdatenbanken bereitstellen:**
   * Stelle sicher, dass die gewünschten FASTA-Datenbanken unter `D:\Epi2Me_Datenbanken\` liegen:
     * `Insekten_COI.fasta`
     * `oomycetes_cox_ref.fasta`
     * `oomycetes_its_ref.fasta`
     * `fusarium_TEF_ref.fasta`
     * `Plant_psbA.fasta`
     * `Plant_rpoC1.fasta`
     * `Plant_atpF_atpH.fasta`
     * `Plant_MatK.fasta`

## Nutzung

1. Öffne **EPI2ME Desktop** und wähle `wf-metabarcoding-generic-v2` aus.
2. Klicke auf **Launch**.
3. Gib den Pfad zum Ordner mit den demultiplexten Barcode-Unterordnern (`reads`, enthält `*.fastq.gz`) an.
4. Wähle die gewünschte `Referenzdatenbank` im Dropdown-Menü aus (oder wähle `custom_fasta` und gib unter `custom_db_path` einen eigenen Pfad an).
5. Passe bei Bedarf die Filterparameter unter *QC, Clustering & BLAST-Filter* an und starte den Lauf.

## Standardparameter (SUP v5.2.0)

| Parameter | Standardwert | Beschreibung |
| :--- | :---: | :--- |
| `min_q` | `15` | Minimaler Qualitätsscore (Q-Score) vor dem Clustering |
| `min_len` / `max_len` | `150` / `1000` | Längenfenster (bp) zur Filterung von Primer-Dimeren und Artefakten |
| `cluster_id` | `0.97` | VSEARCH Clustering-Identität (`0.0–1.0`) |
| `min_cluster_size` | `3` | Minimale Read-Anzahl pro Cluster (schließt Singletons aus) |
| `min_identity` / `min_coverage` | `97` / `80` | Mindest-Identität (`%`) und Abdeckung (`%`) im lokalen BLASTN |
| `ambiguity_delta` | `0.5` | Toleranzbereich (`%`) für Warnungen bei konkurrierenden Arten |
| `min_unclassified_reads` | `20` | Mindest-Readzahl für den probenübergreifenden `Unclassified`-Export |

## Output

Die Ergebnisse befinden sich im Ordner `output/` (bzw. im gewählten `out_dir`):

* `wf-metabarcoding-report.html`: Übersichtsreport mit Datenbank-Stempel (Dateiname, Sequenzanzahl, Stand) und Direktlinks zu allen Auswertungen.
* `summary/abundance_matrix.csv`: Kompakte Matrix mit Read-Counts pro Art und Barcode.
* `summary/wf-metagenomics-counts-species.csv`: Haupttabelle inklusive Gesamtsumme und Taxonomie-Pfad.
* `summary/homology_summary.csv`: Read-gewichtete Identität (`%`), Identitätsspanne (`min`/`max`), Amplicon-Länge (`avg_len_bp`), Abdeckung (`%`), bester Datenbank-Header und `ambiguity_warning` (deutsches Excel-CSV).
* `summary/run_qc_stats.csv`: Qualitäts- und Read-Verlauf pro Barcode (`raw_reads` → `qc_reads` → `clustered_reads` → `classified` / `unclassified`, deutsches Excel-CSV).
* `summary/unclassified_summary.csv`: Übersicht aller probenübergreifenden `Unclassified`-Cluster inklusive Verteilung auf die Barcodes (deutsches Excel-CSV).
* `summary/unclassified_top_clusters.fasta`: Consensus-Sequenzen der `Unclassified`-Cluster für den direkten Abgleich in BOLD Systems oder NCBI BLAST.
* `per_sample/<barcode>/`: Probenbezogene Einzeldateien (`*.taxonomy.tsv`, `*.cluster_counts.tsv`, `*.consensus.kept.fasta`).

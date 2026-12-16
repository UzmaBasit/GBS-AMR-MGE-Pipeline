nextflow.enable.dsl=2

params.samplesheet = params.samplesheet ?: 'input_files/samples.csv'
params.curated_fasta = params.curated_fasta ?: 'input_files/curated_gbs_mges.fna'
params.iceberg_fasta = params.iceberg_fasta ?: 'input_files/iceberg3_unique.fna'
params.iceberg_manifest = params.iceberg_manifest ?: 'input_files/iceberg3_manifest.tsv'
params.outdir = params.outdir ?: 'results'
params.min_identity = params.min_identity ?: 95
params.min_coverage = params.min_coverage ?: 90

process PREP_REFS {
  tag 'MGE references'
  publishDir "${params.outdir}/reference_db", mode: 'copy'
  input:
  path curated
  path iceberg
  output:
  tuple path('curated.n*'), path('iceberg.n*'), emit: databases
  script:
  """
  makeblastdb -in ${curated} -dbtype nucl -out curated -parse_seqids
  makeblastdb -in ${iceberg} -dbtype nucl -out iceberg -parse_seqids
  """
}

process SCREEN_ISOLATE {

  tag "${meta.isolate_id}"
  cpus 1
  memory '2 GB'

  publishDir "${params.outdir}/screening", mode: 'copy', pattern: '*.tsv'

  input:
  tuple val(meta), path(assembly)
  tuple path(curated_db), path(iceberg_db)

  output:
  tuple val(meta), path('*.amr.tsv'), path('*.curated.tsv'), path('*.iceberg.tsv'), emit: reports

  script:
  def id = meta.isolate_id
  def db_option = params.amrfinder_db ? "--database '${params.amrfinder_db}'" : ''

  """
  amrfinder \
    --nucleotide '${assembly}' \
    --organism Streptococcus_agalactiae \
    --plus \
    ${db_option} \
    --threads ${task.cpus} \
    --output '${id}.amr.tsv'

  blastn -query '${assembly}' -db curated -task blastn \
    -num_threads ${task.cpus} \
    -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \
    -out '${id}.curated.tsv'

  blastn -query '${assembly}' -db iceberg -task blastn \
    -num_threads ${task.cpus} \
    -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \
    -out '${id}.iceberg.tsv'
  """
}

process REPORT {

  tag 'Consolidate all isolates'

  publishDir "${params.outdir}/final", mode: 'copy'

  input:
  path reports
  path samplesheet
  path manifest
  val min_identity
  val min_coverage

  output:
  path '01_isolate_summary.tsv'
  path '02_published_mge_matches.tsv'
  path '03_amr_mge_coordinates.tsv'
  path '04_unresolved_amr.tsv'
  path '05_mge_prevalence.tsv'
  path '06_reference_match_audit.tsv'
  path '07_final_amr_classification.tsv'
  path 'summary.json'

  script:
  """
  # reporting_revision=3
  python3 ${projectDir}/bin/summarise.py \
    --reports . \
    --samples '${samplesheet}' \
    --manifest '${manifest}' \
    --min-identity ${min_identity} \
    --min-coverage ${min_coverage} \
    --min-partial-coverage 20 \
    --min-partial-aligned-bp 5000 \
    --min-partial-identity 90 \
    --outdir .
  """
}

workflow {
  rows = Channel.fromPath(params.samplesheet).splitCsv(header: true).map { row ->
    if (!row.isolate_id || !row.assembly_path || !row.subclade) error 'samples.csv requires isolate_id,subclade,assembly_path'
    def f = file(row.assembly_path)
    if (!f.exists()) error "Missing assembly: ${f}"
    tuple([isolate_id:row.isolate_id, subclade:row.subclade], f)
  }
  dbs = PREP_REFS(file(params.curated_fasta), file(params.iceberg_fasta)).databases
  SCREEN_ISOLATE(rows, dbs)
  screening_files = SCREEN_ISOLATE.out.reports
    .flatMap { meta, amr, curated, iceberg ->
        [amr, curated, iceberg]
    }
    .collect()

  REPORT(
      screening_files,
      file(params.samplesheet),
      file(params.iceberg_manifest),
      params.min_identity,
      params.min_coverage
  )  
}

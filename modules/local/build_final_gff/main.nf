nextflow.enable.types = true

process BUILD_FINAL_GFF {

    label 'process_low'
    tag "${meta.id}"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.75':
        'quay.io/biocontainers/biopython:1.75' }"

    input:
    record(
        meta: Map,
        input_gff: Path,
        bacphlip: Path,
        hmmfiles: List<Path>,    // hmmer tables, empty when --annotation_db is not set
        additional_gff: Path?,   // AMR GFF, null when all AMR tools are skipped
        metadata: Path,          // filtered metadata TSV (sequence_id, checkv_quality)
        function_names: List<Path>   // HMMER summaries naming the database identifiers, empty without --annotation_db
    )

    output:
    record(
        meta: meta,
        final_gff: file("${meta.id}_final.gff.gz"),
        hq_gff: file("${meta.id}_high_quality.gff.gz"),  // Complete/High-quality (CheckV) sequences only
        stats: file("${meta.id}_reps_annotation_stats.tsv"),                // proteins annotated per database
        hq_stats: file("${meta.id}_reps_high_quality_annotation_stats.tsv")
    )

    topic:
    tuple(task.process, 'python', eval("python --version 2>&1 | sed 's/Python //g'")) >> 'versions'

    script:
    // hmmer tables and AMR GFF are optional upstream (empty when the step was skipped)
    def hmmer_arg = hmmfiles       ? "--hmmer ${hmmfiles.join(' ')}" : ""
    def gff_arg   = additional_gff ? "--gff ${additional_gff}"       : ""
    def names_arg = function_names ? "--function-names ${function_names.join(' ')}" : ""
    """
    build_final_gff.py \\
        --input ${input_gff} \\
        --output ${meta.id}_final.gff \\
        --bacphlip ${bacphlip} \\
        ${hmmer_arg} \\
        ${gff_arg} \\
        --metadata ${metadata} \\
        --hq-output ${meta.id}_high_quality.gff \\
        --stats ${meta.id}_reps_annotation_stats.tsv \\
        --hq-stats ${meta.id}_reps_high_quality_annotation_stats.tsv \\
        ${names_arg} \\
        --compress-output
    """

    stub:
    """
    echo stub | gzip > ${meta.id}_final.gff.gz
    echo stub | gzip > ${meta.id}_high_quality.gff.gz
    printf "database\\tpercentage_annotated\\ttop_20_functions\\ttotal_proteins\\tannotated_proteins\\n" > ${meta.id}_reps_annotation_stats.tsv
    printf "database\\tpercentage_annotated\\ttop_20_functions\\ttotal_proteins\\tannotated_proteins\\n" > ${meta.id}_reps_high_quality_annotation_stats.tsv
    """
}

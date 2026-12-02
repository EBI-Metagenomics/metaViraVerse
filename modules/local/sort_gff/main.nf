nextflow.enable.types = true

process SORT_GFF {

    label 'process_low'
    tag "$meta.id"

    input:
    record(
        meta: Map,
        gff: Path
    )

    output:
    record(
        meta: meta,
        sorted_gff: file("*sorted*")
    )

    script:
    // input may be plain or gzip-compressed
    def name = gff.name.replaceAll(/\.gz$/, '').replaceAll(/\.gff3?$/, '')
    """
    # keep comment/directive lines (e.g. ##gff-version) on top, sort the records
    gzip -cdf ${gff} > input.gff
    { grep '^#' input.gff || true; grep -v '^#' input.gff | sort -k1,1V -k4,4n || true; } > ${name}.sorted.gff
    rm input.gff
    """

    stub:
    """
    echo stub > ${meta.id}_sorted.gff
    """
}

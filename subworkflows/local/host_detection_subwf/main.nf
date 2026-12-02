nextflow.enable.types = true

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FIND_CONCATENATE as CONCATENATE_IPHOP_GENOME     } from '../../../modules/nf-core/find/concatenate'
include { FIND_CONCATENATE as CONCATENATE_IPHOP_GENUS      } from '../../../modules/nf-core/find/concatenate'
include { IPHOP_PREDICT                                    } from '../../../modules/nf-core/iphop/predict/main'
include { SEQKIT_SPLIT2 as CHUNK_FNA_IPHOP                 } from '../../../modules/nf-core/seqkit/split2'

include { COLLECT_HOST_INFO                                } from '../../../modules/local/spacepharer/collect_crispr_host_info'
include { SPACEPHARER_CREATEDB as SPACEPHARER_CREATEDB     } from '../../../modules/local/spacepharer/createdb'
include { SPACEPHARER_CREATEDB as SPACEPHARER_CREATEDB_REV } from '../../../modules/local/spacepharer/createdb'
include { SPACEPHARER_EASYPREDICT                          } from '../../../modules/local/spacepharer/easy_predict'
include { CHANGE_SPACE_TO_UNDERSCORE                       } from '../../../modules/local/change_space_to_underscore'
include { SANKEY_PLOT as SANKEY_IPHOP_GENUS_HOST           } from '../../../modules/local/sankey_plot/main'
include { SANKEY_PLOT as SANKEY_IPHOP_GENOME_HOST          } from '../../../modules/local/sankey_plot/main'
include { SANKEY_PLOT as SANKEY_IPHOP_GENUS_HOST_REDUCED   } from '../../../modules/local/sankey_plot/main'
include { SANKEY_PLOT as SANKEY_IPHOP_GENOME_HOST_REDUCED  } from '../../../modules/local/sankey_plot/main'
include { SANKEY_PLOT as SANKEY_SPACEPHARER_HOST           } from '../../../modules/local/sankey_plot/main'
include { SANKEY_PLOT as SANKEY_SPACEPHARER_HOST_REDUCED   } from '../../../modules/local/sankey_plot/main'
include { KRONA_KTIMPORTTEXT as KRONA_IPHOP_GENUS_HOST_REDUCED  } from '../../../modules/nf-core/krona/ktimporttext'
include { KRONA_KTIMPORTTEXT as KRONA_IPHOP_GENOME_HOST_REDUCED } from '../../../modules/nf-core/krona/ktimporttext'
include { KRONA_KTIMPORTTEXT as KRONA_SPACEPHARER_HOST_REDUCED  } from '../../../modules/nf-core/krona/ktimporttext'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

record HostParams {
    skip_iphop: Boolean
    iphop_db: Path?
    nucleotide_fasta_chunksize_iphop: Integer
    predict_host_from_custom_spacers: Boolean
    custom_spacers_fasta: Path?
    custom_spacers_metadata: Path?
    custom_genomes_metadata: Path?
}

record HostInput {
    meta: Map
    fna: Path   // representative sequences, uncompressed
}

record IphopGenome {
    meta: Map
    iphop_genome: Path
    iphop_genome_sankey: Path?
    iphop_genome_reduced_sankey: Path?
    iphop_genome_sankey_table: Path?
    iphop_genome_reduced_sankey_table: Path?
    iphop_genome_reduced_counts: Path?        // reduced table the website Sankey and Krona plots are drawn from
    iphop_genome_reduced_krona: Path?
}

record IphopGenus {
    meta: Map
    iphop_genus: Path
    iphop_genus_sankey: Path?
    iphop_genus_reduced_sankey: Path?
    iphop_genus_sankey_table: Path?
    iphop_genus_reduced_sankey_table: Path?
    iphop_genus_reduced_counts: Path?        // reduced table the website Sankey and Krona plots are drawn from
    iphop_genus_reduced_krona: Path?
}

record SpacepharerHost {
    meta: Map
    spacepharer: Path
    spacepharer_predictions: Path
    spacepharer_lineage_json: Path
    spacepharer_sankey: Path?
    spacepharer_reduced_sankey: Path?
    spacepharer_sankey_table: Path?
    spacepharer_reduced_sankey_table: Path?
    spacepharer_reduced_counts: Path?        // reduced table the website Sankey and Krona plots are drawn from
    spacepharer_reduced_krona: Path?
}

// iPHoP fields are null when iPHoP is skipped, SpacePHARER fields without --predict_host_from_custom_spacers
record HostResult {
    meta: Map
    iphop_genome: Path?
    iphop_genome_sankey: Path?
    iphop_genome_reduced_sankey: Path?
    iphop_genome_sankey_table: Path?
    iphop_genome_reduced_sankey_table: Path?
    iphop_genus: Path?
    iphop_genus_sankey: Path?
    iphop_genus_reduced_sankey: Path?
    iphop_genus_sankey_table: Path?
    iphop_genus_reduced_sankey_table: Path?
    spacepharer: Path?                  // host chosen per virus
    spacepharer_predictions: Path?
    spacepharer_lineage_json: Path?
    spacepharer_sankey: Path?
    spacepharer_reduced_sankey: Path?
    spacepharer_sankey_table: Path?
    spacepharer_reduced_sankey_table: Path?
    iphop_genome_reduced_counts: Path?  // reduced tables the website Sankey and Krona plots are drawn from
    iphop_genome_reduced_krona: Path?
    iphop_genus_reduced_counts: Path?
    iphop_genus_reduced_krona: Path?
    spacepharer_reduced_counts: Path?
    spacepharer_reduced_krona: Path?
}

record KronaPlot {
    meta: Map
    krona: Path
}

workflow HOST_DETECTION {

    take:
    fna: Channel<HostInput>
    mapfile: Value<Path>
    opts: HostParams

    main:

    def iphop_host_genome: Channel<IphopGenome> = channel.empty()
    def iphop_host_genus: Channel<IphopGenus> = channel.empty()
    def spacepharer_host: Channel<SpacepharerHost> = channel.empty()

    if ( !opts.skip_iphop ) {
        chunks = CHUNK_FNA_IPHOP (
            fna.map { r -> tuple(r.meta, r.fna) },
            [],                                        // length: (disabled) max number of nucleotides per chunk
            opts.nucleotide_fasta_chunksize_iphop,     // size: max number of sequences per chunk
        )
        // a single chunk is emitted as a path, several as a list: transpose handles both
        def ch_fna_chunks = chunks.chunked_output.transpose()

        iphop = IPHOP_PREDICT (
            ch_fna_chunks,
            opts.iphop_db
        )

        iphop_genome = CONCATENATE_IPHOP_GENOME (
            iphop.iphop_genome
                .map { meta, files -> tuple(meta + [id: "${meta.id}_genome"], files) }
                .groupTuple(),
            1
        )

        iphop_genus = CONCATENATE_IPHOP_GENUS (
            iphop.iphop_genus
                .map { meta, files -> tuple(meta + [id: "${meta.id}_genus"], files) }
                .groupTuple(),
            1
        )

        // Plot Sankey for hosts reduced to genus and top 20 hits for website
        genus_reduced = SANKEY_IPHOP_GENUS_HOST_REDUCED (
            iphop_genus.file_out.map { meta, table -> record(meta: meta, table: table) }
        )
        genome_reduced = SANKEY_IPHOP_GENOME_HOST_REDUCED (
            iphop_genome.file_out.map { meta, table -> record(meta: meta, table: table) }
        )
        // Krona of the same reduced tables, for website
        def genus_reduced_krona: Channel<KronaPlot> = KRONA_IPHOP_GENUS_HOST_REDUCED (
            genus_reduced.filter { r -> r.krona_tsv }.map { r -> tuple(r.meta, r.krona_tsv) }
        ).html.map { meta, html -> record(meta: meta, krona: html) }
        def genome_reduced_krona: Channel<KronaPlot> = KRONA_IPHOP_GENOME_HOST_REDUCED (
            genome_reduced.filter { r -> r.krona_tsv }.map { r -> tuple(r.meta, r.krona_tsv) }
        ).html.map { meta, html -> record(meta: meta, krona: html) }
        // Plot Sankey for hosts
        genus_sankey = SANKEY_IPHOP_GENUS_HOST (
            iphop_genus.file_out.map { meta, table -> record(meta: meta, table: table) }
        )
        genome_sankey = SANKEY_IPHOP_GENOME_HOST (
            iphop_genome.file_out.map { meta, table -> record(meta: meta, table: table) }
        )

        // the tables carry a renamed meta (<id>_genome / <id>_genus): join on it, then attach the input's meta
        def genome_files = iphop_genome.file_out.map { meta, table -> record(meta: meta, iphop_genome: table) }
            .join(genome_sankey.map { r -> record(meta: r.meta, iphop_genome_sankey: r.sankey_html, iphop_genome_sankey_table: r.sankey_tsv) }, by: 'meta')
            .join(genome_reduced.map { r -> record(meta: r.meta, iphop_genome_reduced_sankey: r.sankey_html, iphop_genome_reduced_sankey_table: r.sankey_tsv, iphop_genome_reduced_counts: r.krona_tsv) }, by: 'meta')
            .join(genome_reduced_krona.map { r -> record(meta: r.meta, iphop_genome_reduced_krona: r.krona) }, by: 'meta', remainder: true)
        def genus_files = iphop_genus.file_out.map { meta, table -> record(meta: meta, iphop_genus: table) }
            .join(genus_sankey.map { r -> record(meta: r.meta, iphop_genus_sankey: r.sankey_html, iphop_genus_sankey_table: r.sankey_tsv) }, by: 'meta')
            .join(genus_reduced.map { r -> record(meta: r.meta, iphop_genus_reduced_sankey: r.sankey_html, iphop_genus_reduced_sankey_table: r.sankey_tsv, iphop_genus_reduced_counts: r.krona_tsv) }, by: 'meta')
            .join(genus_reduced_krona.map { r -> record(meta: r.meta, iphop_genus_reduced_krona: r.krona) }, by: 'meta', remainder: true)

        iphop_host_genome = fna
            .combine(genome_files)
            .map { r, host ->
                record(
                    meta: r.meta,
                    iphop_genome: host.iphop_genome,
                    iphop_genome_sankey: host.iphop_genome_sankey,
                    iphop_genome_reduced_sankey: host.iphop_genome_reduced_sankey,
                    iphop_genome_sankey_table: host.iphop_genome_sankey_table,
                    iphop_genome_reduced_sankey_table: host.iphop_genome_reduced_sankey_table,
                    iphop_genome_reduced_counts: host.iphop_genome_reduced_counts,
                    iphop_genome_reduced_krona: host.iphop_genome_reduced_krona
                )
            }
        iphop_host_genus = fna
            .combine(genus_files)
            .map { r, host ->
                record(
                    meta: r.meta,
                    iphop_genus: host.iphop_genus,
                    iphop_genus_sankey: host.iphop_genus_sankey,
                    iphop_genus_reduced_sankey: host.iphop_genus_reduced_sankey,
                    iphop_genus_sankey_table: host.iphop_genus_sankey_table,
                    iphop_genus_reduced_sankey_table: host.iphop_genus_reduced_sankey_table,
                    iphop_genus_reduced_counts: host.iphop_genus_reduced_counts,
                    iphop_genus_reduced_krona: host.iphop_genus_reduced_krona
                )
            }
    }

    if ( opts.predict_host_from_custom_spacers ) {
        sanitised = CHANGE_SPACE_TO_UNDERSCORE(
            fna.map { r -> record(meta: r.meta, fasta: r.fna) }
        )
        sanitised_fasta = sanitised.map { r -> record(meta: r.meta, fasta: r.sanitised_fasta) }

        target_db = SPACEPHARER_CREATEDB (
            sanitised_fasta,
            "targetSetDB"
        )

        target_db_rev = SPACEPHARER_CREATEDB_REV (
            sanitised_fasta,
            "targetSetDB_rev"
        )

        predictions = SPACEPHARER_EASYPREDICT(
            target_db.map { r -> record(meta: r.meta, target_db: r.db) }
                .join(target_db_rev.map { r -> record(meta: r.meta, target_db_rev: r.db) }, by: 'meta')
                .map { r ->
                    record(
                        meta: [id: 'spacers'],
                        crispr_fasta: opts.custom_spacers_fasta,
                        target_db: r.target_db,
                        target_db_rev: r.target_db_rev
                    )
                },
            "targetSetDB"
        )

        host_info = COLLECT_HOST_INFO (
           predictions,
           opts.custom_spacers_metadata,
           mapfile,
           opts.custom_genomes_metadata
        )

        spacepharer_sankey = SANKEY_SPACEPHARER_HOST (
            host_info.map { r -> record(meta: r.meta, table: r.tsv) }
        )

        spacepharer_reduced = SANKEY_SPACEPHARER_HOST_REDUCED (
            host_info.map { r -> record(meta: r.meta, table: r.tsv) }
        )

        def spacepharer_reduced_krona: Channel<KronaPlot> = KRONA_SPACEPHARER_HOST_REDUCED (
            spacepharer_reduced.filter { r -> r.krona_tsv }.map { r -> tuple(r.meta, r.krona_tsv) }
        ).html.map { meta, html -> record(meta: meta, krona: html) }

        // predictions carry the spacers' meta: join on it, then attach the input's meta
        def spacepharer_files = host_info
            .join(predictions, by: 'meta')
            .join(spacepharer_sankey.map { r -> record(meta: r.meta, spacepharer_sankey: r.sankey_html, spacepharer_sankey_table: r.sankey_tsv) }, by: 'meta')
            .join(spacepharer_reduced.map { r -> record(meta: r.meta, spacepharer_reduced_sankey: r.sankey_html, spacepharer_reduced_sankey_table: r.sankey_tsv, spacepharer_reduced_counts: r.krona_tsv) }, by: 'meta')
            .join(spacepharer_reduced_krona.map { r -> record(meta: r.meta, spacepharer_reduced_krona: r.krona) }, by: 'meta', remainder: true)

        spacepharer_host = fna
            .combine(spacepharer_files)
            .map { r, host ->
                record(
                    meta: r.meta,
                    spacepharer: host.tsv,
                    spacepharer_predictions: host.predictions,
                    spacepharer_lineage_json: host.lineage_comparison_json,
                    spacepharer_sankey: host.spacepharer_sankey,
                    spacepharer_reduced_sankey: host.spacepharer_reduced_sankey,
                    spacepharer_sankey_table: host.spacepharer_sankey_table,
                    spacepharer_reduced_sankey_table: host.spacepharer_reduced_sankey_table,
                    spacepharer_reduced_counts: host.spacepharer_reduced_counts,
                    spacepharer_reduced_krona: host.spacepharer_reduced_krona
                )
            }
    }

    // Steps above are optional: their fields are null when skipped
    hosts = fna
        .map { r -> record(meta: r.meta) }
        .join(iphop_host_genome, by: 'meta', remainder: true)
        .join(iphop_host_genus, by: 'meta', remainder: true)
        .join(spacepharer_host, by: 'meta', remainder: true)
        .map { r ->
            record(
                meta: r.meta,
                iphop_genome: r.iphop_genome, iphop_genome_sankey: r.iphop_genome_sankey, iphop_genome_reduced_sankey: r.iphop_genome_reduced_sankey,
                iphop_genus: r.iphop_genus, iphop_genus_sankey: r.iphop_genus_sankey, iphop_genus_reduced_sankey: r.iphop_genus_reduced_sankey,
                spacepharer: r.spacepharer, spacepharer_predictions: r.spacepharer_predictions,
                spacepharer_lineage_json: r.spacepharer_lineage_json,
                spacepharer_sankey: r.spacepharer_sankey, spacepharer_reduced_sankey: r.spacepharer_reduced_sankey,
                iphop_genome_sankey_table: r.iphop_genome_sankey_table, iphop_genome_reduced_sankey_table: r.iphop_genome_reduced_sankey_table,
                iphop_genus_sankey_table: r.iphop_genus_sankey_table, iphop_genus_reduced_sankey_table: r.iphop_genus_reduced_sankey_table,
                spacepharer_sankey_table: r.spacepharer_sankey_table, spacepharer_reduced_sankey_table: r.spacepharer_reduced_sankey_table,
                iphop_genome_reduced_counts: r.iphop_genome_reduced_counts, iphop_genome_reduced_krona: r.iphop_genome_reduced_krona,
                iphop_genus_reduced_counts: r.iphop_genus_reduced_counts, iphop_genus_reduced_krona: r.iphop_genus_reduced_krona,
                spacepharer_reduced_counts: r.spacepharer_reduced_counts, spacepharer_reduced_krona: r.spacepharer_reduced_krona
            )
        }

    emit:
    hosts: Channel<HostResult> = hosts
}

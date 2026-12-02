# EBI-Metagenomics/metaviraverse: Output

## Introduction

This document describes the output produced by the pipeline. The pipeline builds a viral catalogue and a plasmid catalogue from predicted viral sequences, prophages and plasmids. Results are organised under two top-level directories, **viruses/** and **plasmids/**, plus supporting directories for intermediate data, QC and pipeline metadata.

The directories listed below are created in the results directory when the pipeline finishes. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline produces the following outputs:

- [Metadata](#metadata) - combined metadata for the viral and plasmid catalogues
- [Viruses](#viruses) - viral sequences and prophages, clustered and annotated with taxonomy, host, lifestyle and function
- [Plasmids](#plasmids) - plasmid sequences, clustered and annotated with AMR genes and MOB typing
- [Sankey tables](#sankey-tables) - the tables every Sankey plot is drawn from
- [Catalogue summary](#catalogue-summary) - top-level statistics and README of the catalogue
- [Additional data](#additional-data) - intermediate files produced while preparing the input (renaming, quality control, rRNA detection, sequence splitting)
- [MultiQC](#multiqc) - aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - reports and metrics generated during the workflow execution

## Metadata

`viruses-all-metadata.tsv.gz` and `plasmids-all-metadata.tsv.gz` list every sequence in the catalogue. Each row contains the sequence identifiers, the sample, project and biome it came from, the taxonomic lineage of the source genome, and the sequence length and checksum. For viruses, the table also includes CheckV quality metrics and the taxonomy assigned by VITAP, ViPhOGs and geNomad. `viruses-cluster-stats.tsv.gz` summarises each viral cluster, one row per cluster representative.

<details markdown="1">
<summary>Output files</summary>

- `viruses/viruses-all-metadata.tsv.gz`: one row per **input** viral sequence or prophage (before clustering), combining source, quality and taxonomy information.
- `viruses/viruses-cluster-stats.tsv.gz`: one row per viral **cluster representative**, with per-cluster statistics (cluster size, mean gene and viral-gene counts, biomes and source types in the cluster, completeness and contamination ranges).
- `plasmids/plasmids-all-metadata.tsv.gz`: one row per **input** plasmid sequence (before clustering).

</details>

Missing values are written as `missing` by the metadata step, or as `NA` / `not-provided` when the value was already absent in an earlier step. In the tables below, **Can be missing** says whether a column can hold one of these values instead of real data, and when.

<details markdown="1">
<summary>Columns of <code>viruses-all-metadata.tsv.gz</code></summary>

| Column                      | Can be missing       | Description                                                                                                                                                                                                                                                 |
| --------------------------- | -------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ID`                        | No                   | Catalogue identifier assigned by the pipeline (e.g. `MGYV0000000001`).                                                                                                                                                                                      |
| `Original_ID`               | No                   | Original sequence name from the input, e.g. `MGYG000519004_12\|viral_sequence-1:32972` (source genome, contig, sequence type and coordinates).                                                                                                              |
| `Source_of_prediction`      | Yes (`NA`)           | Tool that predicted the sequence, taken from the source column of its GFF record (e.g. `geNomad`); `third_party` for sequences from `--third_party_input`.                                                                                                  |
| `rRNA`                      | Yes (`not-provided`) | `Yes` if barrnap found an rRNA gene on the sequence, otherwise `No`; `not-provided` when rRNA detection was skipped (`--skip_rrna_detection`).                                                                                                              |
| `Cluster_rep`               | Yes (`missing`)      | `ID` of the representative of the cluster this sequence belongs to; equal to `ID` for representatives.                                                                                                                                                      |
| `vitap_lineage`             | Yes (`missing`)      | Taxonomy assigned by VITAP. Only cluster representatives are classified, so other members are `missing`; also `missing` when VITAP gave no assignment or was skipped.                                                                                       |
| `viphogs_lineage`           | Yes (`missing`)      | Taxonomy assigned from ViPhOG HMM hits, semicolon-separated from superkingdom to genus. Same rules as `vitap_lineage`.                                                                                                                                      |
| `genomad_lineage`           | Yes (`missing`)      | Taxonomy assigned by geNomad. Same rules as `vitap_lineage`.                                                                                                                                                                                                |
| `Host_iphop_genome_lineage` | Yes (`missing`)      | Host lineage (GTDB, down to species) of the highest-confidence iPHoP genome-level prediction. `missing` when iPHoP found no host or was skipped (`--skip_iphop`).                                                                                           |
| `Host_iphop_genus_lineage`  | Yes (`missing`)      | Host lineage (GTDB, down to genus) of the highest-confidence iPHoP genus-level prediction. Same rules as `Host_iphop_genome_lineage`.                                                                                                                       |
| `Host_spacepharer_lineage`  | Yes (`missing`)      | Host lineage from the best (lowest e-value) SpacePHARER CRISPR spacer match. Only filled when `--predict_host_from_custom_spacers` is used.                                                                                                                 |
| `Source`                    | Yes (`NA`)           | Type of the source the sequence came from: `genome` (isolate genome) or `metagenome` (MAG).                                                                                                                                                                 |
| `Biome`                     | Yes (`NA`)           | Biome(s) of the input catalogue(s) the sequence was found in, comma-separated when an identical sequence came from several. When the samplesheet gives no biome, the `biome_id` of `--analyses_metadata` for sequences of MGnify analyses.                  |
| `Source_accession`          | Yes (`missing`)      | Accession of the source genome (e.g. `GCA_001650725`). For sequences of MGnify analyses (named `<ERZ accession>\|...`), the analysis accession from `--analyses_metadata`. `missing` for third-party sequences or sources absent from both metadata tables. |
| `Source_lineage`            | Yes (`missing`)      | GTDB lineage of the source genome (the MAG the sequence was found in). For sequences of MGnify analyses, the CAT_pack lineage of their contig from `--contigs_taxonomy` (taxids translated into names with `--ncbi_db`; a lineage that cannot be translated is kept as taxids). `missing` for third-party sequences and when neither table has the source.                                                                                                                |
| `Source_sample`             | Yes (`missing`)      | ENA/BioSample accession of the sample the source genome or analysis came from (`sample_id` of `--analyses_metadata` for analyses). Same rules as `Source_accession`.                                                                                        |
| `Source_project`            | Yes (`missing`)      | ENA study/project accession of the source genome or analysis (`study_id` of `--analyses_metadata` for analyses). Same rules as `Source_accession`.                                                                                                          |
| `Sequence_length`           | No                   | Sequence length in bp.                                                                                                                                                                                                                                      |
| `Sequence_sha256`           | No                   | SHA-256 checksum of the (upper-case) nucleotide sequence, used to detect duplicates.                                                                                                                                                                        |
| `checkv_quality`            | Yes (`NA`)           | CheckV quality tier (`Complete`, `High-quality`, `Medium-quality`, `Low-quality`, `Not-determined`). All CheckV columns are `NA` when CheckV was skipped (`--skip_checkv`).                                                                                 |
| `miuvig_quality`            | Yes (`NA`)           | Quality tier following the MIUViG standard (`High-quality`, `Genome-fragment`, ...).                                                                                                                                                                        |
| `completeness`              | Yes (`NA`)           | Estimated completeness (%); `NA` when CheckV could not estimate it.                                                                                                                                                                                         |
| `completeness_method`       | Yes (`NA`)           | Method CheckV used to estimate completeness (e.g. AAI-based, HMM-based).                                                                                                                                                                                    |
| `contamination`             | Yes (`NA`)           | Estimated contamination (%): the share of the sequence identified as host-derived.                                                                                                                                                                          |
| `provirus`                  | Yes (`NA`)           | `Yes` if CheckV identified the sequence as a provirus (with flanking host regions), otherwise `No`.                                                                                                                                                         |
| `proviral_length`           | Yes (`NA`)           | Length (bp) of the viral region when `provirus` is `Yes`.                                                                                                                                                                                                   |
| `kmer_freq`                 | Yes (`NA`)           | Average k-mer frequency; values well above 1 indicate a sequence with repeated regions (possible assembly artefact).                                                                                                                                        |

</details>

<details markdown="1">
<summary>Columns of <code>viruses-cluster-stats.tsv.gz</code></summary>

One row per viral cluster, described by its representative and by aggregates over all cluster members.

| Column                        | Can be missing  | Description                                                                                                      |
| ----------------------------- | --------------- | ---------------------------------------------------------------------------------------------------------------- |
| `Rep_ID`                      | No              | `ID` of the cluster representative.                                                                              |
| `Rep_vitap_lineage`           | Yes (`missing`) | VITAP taxonomy of the representative; `missing` when there was no assignment or VITAP was skipped.               |
| `Rep_viphogs_lineage`         | Yes (`missing`) | ViPhOGs taxonomy of the representative. Same rules as `Rep_vitap_lineage`.                                       |
| `Rep_genomad_lineage`         | Yes (`missing`) | geNomad taxonomy of the representative. Same rules as `Rep_vitap_lineage`.                                       |
| `Rep_source`                  | Yes (`missing`) | Source type of the representative: `genome` or `metagenome`.                                                     |
| `Rep_biome`                   | Yes (`missing`) | Biome(s) of the representative, comma-separated.                                                                 |
| `cluster_size`                | No              | Number of sequences in the cluster, including the representative.                                                |
| `cluster_mean_viral_genes`    | Yes (`missing`) | Mean number of viral genes (from CheckV) across cluster members; `missing` when no member has CheckV data.       |
| `cluster_mean_gene_count`     | Yes (`missing`) | Mean number of genes (from CheckV) across cluster members. Same rules as `cluster_mean_viral_genes`.             |
| `cluster_biomes`              | Yes (`missing`) | All biomes found across cluster members, semicolon-separated.                                                    |
| `cluster_types`               | Yes (`missing`) | All source types found across cluster members (`genome`, `metagenome`), semicolon-separated.                     |
| `cluster_completeness_range`  | Yes (`missing`) | Range of CheckV completeness across members (`min-max`, or a single value when only one member has an estimate). |
| `cluster_contamination_range` | Yes (`missing`) | Range of CheckV contamination across members, in the same format as `cluster_completeness_range`.                |

</details>

<details markdown="1">
<summary>Columns of <code>plasmids-all-metadata.tsv.gz</code></summary>

Plasmids are not assessed with CheckV and are not assigned viral taxonomy or hosts, so this table has a subset of the virus columns.

| Column             | Can be missing  | Description                                                                                                                                                         |
| ------------------ | --------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ID`               | No              | Catalogue identifier assigned by the pipeline.                                                                                                                      |
| `Original_ID`      | No              | Original sequence name from the input (source genome, contig, sequence type and coordinates).                                                                       |
| `Cluster_rep`      | Yes (`missing`) | `ID` of the representative of the cluster this plasmid belongs to; equal to `ID` for representatives.                                                               |
| `Source`           | Yes (`NA`)      | Type of the source the plasmid came from: `genome` or `metagenome`.                                                                                                 |
| `Biome`            | Yes (`NA`)      | Biome(s) of the input catalogue(s) the plasmid was found in, comma-separated.                                                                                       |
| `Source_accession` | Yes (`missing`) | Accession of the source genome, or of the MGnify analysis (`--analyses_metadata`). `missing` for third-party sequences or sources absent from both metadata tables. |
| `Source_lineage`   | Yes (`missing`) | GTDB lineage of the source genome, which is also treated as the plasmid host; for MGnify analyses the CAT_pack lineage of the contig (`--contigs_taxonomy`). Same rules as in the viral table.                                                     |
| `Source_sample`    | Yes (`missing`) | ENA/BioSample accession of the sample the source genome or analysis came from. Same rules as `Source_accession`.                                                    |
| `Source_project`   | Yes (`missing`) | ENA study/project accession of the source genome or analysis. Same rules as `Source_accession`.                                                                     |
| `Sequence_length`  | No              | Sequence length in bp.                                                                                                                                              |
| `Sequence_sha256`  | No              | SHA-256 checksum of the (upper-case) nucleotide sequence.                                                                                                           |

</details>

## Viruses

Viral sequences and prophages predicted upstream (for example by [VIRify](https://github.com/EBI-Metagenomics/emg-viral-pipeline) or the [mobilome-annotation-pipeline](https://github.com/EBI-Metagenomics/mobilome-annotation-pipeline)) are pooled into a single **viruses** set and clustered, and the cluster representatives are annotated.

<details markdown="1">
<summary>Output files</summary>

- `viruses/`
  - `prophages.fna.gz`, `prophages.faa.gz`, `prophages.gff.gz`: nucleotide sequences, proteins and GFF annotation of all prophages.
  - `viral_sequences.fna.gz`, `viral_sequences.faa.gz`, `viral_sequences.gff.gz`: nucleotide sequences, proteins and GFF annotation of all viral sequences.
  - `viruses-all-metadata.tsv.gz`: one row per **input** viral sequence or prophage (before clustering), combining source, quality and taxonomy information.
  - `viruses-cluster-stats.tsv.gz`: one row per viral **cluster representative**, with per-cluster statistics (cluster size, mean gene and viral-gene counts, biomes and source types in the cluster, completeness and contamination ranges).
  - `clustering/`: only produced by the alternative clustering methods: the CheckV pairwise ANI and ANI clusters tables (`--cluster_vclust false`), or the [vjdb-clustering](https://github.com/maltesie/vjdb-clustering) membership table `vjdb1_merged_reps.csv` (`--viral_clustering vjdb`; one row per sequence with its cluster representative in `cluster_rep`).
  - `cluster_representatives/`: results for the cluster representatives. Sequences are clustered with [vclust](https://github.com/refresh-bio/vclust) at 95% ANI and 85% coverage (or with vjdb-clustering, see `--viral_clustering`).
    - `viruses_reps.fasta.gz`, `viruses_reps.faa.gz`: nucleotide and protein sequences of one representative per viral cluster.
    - `viruses_reps_annotated.gff.gz`: GFF of the representatives, enriched with lifestyle (BACPHLIP), CheckV quality (`checkv_quality`, on the sequence-level `viral_sequence`/`prophage` records), HMMER (e.g. PVOG, TIGRFAM) and AMR annotations. Attributes with an empty or `-` value are left out.
    - `viruses_reps_high_quality_annotated.gff.gz`, `viruses_reps_high_quality_annotated.gff.gz.tbi`: the same annotated GFF restricted to representatives with CheckV quality `Complete` or `High-quality`; sorted, bgzip-compressed and tabix-indexed.
    - `functional_annotation/`
      - `amr/`
        - `viruses_amrfinderplus.tsv`, `viruses_deeparg.tsv`, `viruses_rgi.tsv`: antimicrobial resistance calls from [AMRFinderPlus](https://github.com/ncbi/amr), [DeepARG](https://github.com/gaarangoa/deeparg) and [RGI](https://github.com/arpcard/rgi) (DeepARG and RGI in [hAMRonization](https://github.com/pha4ge/hAMRonization) format), one file per tool that was run.
        - `integrated_viruses.gff`: GFF with the AMR annotations merged in.
      - `hmmer/`: [HMMER](http://hmmer.org/) hits against HMM profile databases (`*.tbl.gz`), with a per-accession function summary (`*_summary.tsv.gz`).
      - `lifestyle/`: virulent/temperate lifestyle prediction from [BACPHLIP](https://github.com/adamhockenberry/bacphlip) (`viruses.bacphlip.gz`).
      - `website/`: protein annotation statistics of `viruses_reps_annotated.gff.gz` (`viruses_reps_annotation_stats.tsv`) and of the high-quality GFF (`viruses_reps_high_quality_annotation_stats.tsv`). Columns `database`, `percentage_annotated`, `top_20_functions`, `total_proteins` and `annotated_proteins`; the first row (`any`) counts proteins with any functional annotation, then one row per database by decreasing percentage. Gene-calling attributes (`ID`, `mge_location`, `locus_tag`, `inference`, `Name`, `gene`, `Note`, `Parent`) and uninformative products (e.g. `hypothetical protein`) do not count; `<db>_accession`/`<db>_description` and the attribute `<db>` count as the same database (e.g. `pfam`), except the MGnify `cog` attribute (COG functional category letters), reported as `cog_category`. `top_20_functions` lists the 20 most frequent functions of the database, `;`-separated, as `<name> [<identifier>] (<% of all proteins>)`, e.g. `terminase large subunit [pVOG0178] (4.21%); portal protein [pVOG0168] (3.10%)`. Names of HMMER database identifiers come from the HMMER summaries (`hmmer/*_summary.tsv.gz`, from the metadata tables of `--annotation_db`), COG categories are named, and identifiers without a known name are shown alone (`product` shows the product). Shares below 0.005% are shown as `<0.01%`; `|NA` is removed from mobileOG labels (e.g. `mobileOG_000053972|integration/excision`). `missing` in the `any` row. Database names are upper case (e.g. `PFAM`, `PVOG`, `COG_CATEGORY`), except `KOfam_all`, `KOfam_prokaryote`, `KOfam_eukaryote`, `EggNOG`, `AMRFinder`, `ontology_term`, `PathoFact2`, `MetHMMDB`, `antiSMASH`, `NFixDB`, `DefenseFinder`, `AMR_tools`, `mobileOG` and `ViPhOGs`. `product`, `mobile_element_type`, `dbxref` and `ec_number` have no row of their own but count in the `any` row.
    - `host_detection/`
      Each tool directory below has a `website/` subdirectory with reduced plots (class level, 20 most frequent taxa per level, the rest merged into `Other`): a Sankey plot (`*_sankey.html`) with its links table (`*_sankey.tsv`, see [Sankey tables](#sankey-tables)), a Krona plot (`*_krona.html`), and the reduced table both are drawn from (`*_counts.tsv`, Krona text format: number of sequences, then one column per rank, no header).
      - `iphop/`: host predictions from [iPHoP](https://bitbucket.org/srouxjgi/iphop) at genome level (`iphop_genome.csv`) and genus level (`iphop_genus.csv`), with full Sankey plots of the predicted host taxonomy for each (`iphop_genome_sankey.html`, `iphop_genus_sankey.html`, each with its table ending in `.tsv`).
        - `website/`: `iphop_genome_reduced_*` and `iphop_genus_reduced_*` (`_sankey.html`, `_sankey.tsv`, `_krona.html`, `_counts.tsv`).
      - `spacepharer/`: CRISPR spacer-based host predictions from [SpacePHARER](https://github.com/soedinglab/spacepharer); only produced when `--predict_host_from_custom_spacers` is used.
        - `spacers_predictions.tsv`: matches between the provided spacers and the viral sequences.
        - `lineage_comparison.json`: rank-by-rank comparison between the predicted host and the source genome (MAG) the virus came from.
        - `custom_chosen_host.tsv`: host assigned to each virus from the provided spacer database.
        - `spacepharer_sankey.html`, `spacepharer_sankey.tsv`: Sankey plot of the predicted host taxonomy and its table.
        - `website/`: `spacepharer_reduced_sankey.html`, `spacepharer_reduced_sankey.tsv`, `spacepharer_reduced_krona.html`, `spacepharer_reduced_counts.tsv`.
      - `source_genomes/`: taxonomy of the source genomes (MAGs) the cluster representatives were found in (one sequence per cluster): full Sankey plot `viruses_reps_source_sankey.html` with its table `viruses_reps_source_sankey.tsv`.
        - `website/`: `viruses_reps_source_reduced_sankey.html`, `viruses_reps_source_reduced_sankey.tsv`, `viruses_reps_source_reduced_krona.html`, `viruses_reps_source_reduced_counts.tsv`.
    - `taxonomy/`
      - `genomad/`: [geNomad](https://github.com/apcamargo/genomad) taxonomy calls (`viruses.tsv`), taxonomy combined with metadata and counts (`viruses_genomad_taxonomy_counts.tsv`), interactive Krona and Sankey plots (`genomad_sankey.html`, with its table `genomad_sankey.tsv`), and iTOL annotation files (`itol_genomad/`).
      - `viphogs/`: [ViPhOGs-based](https://www.mdpi.com/1999-4915/13/6/1164) taxonomy assignment (`viruses_reps_annotation.tsv`, `viruses_reps_annotation_taxonomy.tsv`), taxonomy tables (`viruses_modified*.tsv`, `viruses_viphogs_taxonomy_counts.tsv`), Krona and Sankey plots (`viphogs_sankey.html`, `viphogs_sankey.tsv`), and iTOL files (`itol_viphogs/`).
      - `vitap/`: [VITAP](https://github.com/DrKaiyangZheng/VITAP) taxonomy assignment and counts (`viruses_vitap_taxonomy_counts.tsv`), Krona and Sankey plots (`vitap_sankey.html`, `vitap_sankey.tsv`), and iTOL files (`itol_vitap/`).
    - `protein_clusters_phammseqs/`: proteins grouped into families ("phams") with [PhaMMseqs](https://github.com/chg60/phammseqs); not produced with `--skip_phammseqs`.
      - `viruses_phams.tsv`: each protein (`proteinID`, with its description) and the pham it belongs to (`phamID`).
      - `viruses_cluster_size_distribution.tsv`/`.png`, `viruses_cluster_rank_abundance.png`: number of phams and proteins per pham size.
      - `viruses_top_functions.tsv`/`.png`: protein functions ranked by number of proteins ("hypothetical protein" and "putative protein" excluded), with the number of phams each is spread over.
      - `viruses_cluster_function_purity.tsv`/`.png`: for each pham, the share of its annotated proteins that carry its main function.
      - `viruses_clustering_stats.tsv`: pham size statistics and agreement between phams and protein functions (mutual information, normalised and adjusted mutual information, adjusted Rand score, homogeneity, completeness, V-measure).

</details>

Viral sequences and prophages are pooled and clustered, and one representative per cluster is carried forward for annotation; its results are collected under `cluster_representatives/`. Taxonomy is assigned independently by three tools (geNomad, ViPhOGs and VITAP), each with its own directory under `taxonomy/` containing a lineage table, counts, and Krona, Sankey and iTOL visualisations. Hosts are predicted with iPHoP (genome and genus level) and, optionally, by CRISPR spacer matching with SpacePHARER. Lifestyle (virulent or temperate) is predicted with BACPHLIP. Proteins are annotated for AMR genes (AMRFinderPlus, DeepARG, RGI) and against the PVOG and TIGRFAM HMM databases, and these annotations are merged with the lifestyle call into `viruses_reps_annotated.gff.gz`.

## Plasmids

<details markdown="1">
<summary>Output files</summary>

- `plasmids/`
  - `plasmids-all-metadata.tsv.gz`: one row per **input** plasmid sequence (before clustering).
  - `plasmids.fna.gz`, `plasmids.faa.gz`, `plasmids.gff.gz`: nucleotide sequences, proteins and GFF annotation of all plasmids (before clustering).
  - `cluster_representatives/`: results for the cluster representatives. Sequences are clustered with [vclust](https://github.com/refresh-bio/vclust): pairs with at least 70% ANI and 50% coverage are clustered with the Leiden algorithm at gANI 0.35.
    - `plasmids_reps.fasta.gz`, `plasmids_reps.faa.gz`, `plasmids_reps.gff.gz` (with `.fai`/`.gzi`/`.tbi` indices): nucleotide sequences, proteins and GFF of one representative per plasmid cluster.
    - `host_detection/source_genomes/`: taxonomy of the source genomes (MAGs) the cluster representatives were found in (one sequence per cluster): full Sankey plot `plasmids_reps_source_sankey.html` with its table `plasmids_reps_source_sankey.tsv`.
      - `website/`: reduced plots (20 most frequent taxa per level, the rest merged into `Other`) and the table both are drawn from: `plasmids_reps_source_reduced_sankey.html`, `plasmids_reps_source_reduced_sankey.tsv`, `plasmids_reps_source_reduced_krona.html`, `plasmids_reps_source_reduced_counts.tsv` (Krona text format).
    - `plasmids_annotated.gff.gz`: GFF of the representatives, enriched with AMR, MOB-suite and plaSquid annotations.
    - `functional_annotation/`
      - `mobility_stats_final.json`: summary counts combining plaSquid evidence (proteins with RIP, MOB and Inc hits) and MOB-suite predicted mobility (conjugative, mobilizable, non-mobilizable).
      - `amr/`: not produced when all `--skip_<tool>_for_plasmids` flags are set.
        - `plasmids_amrfinderplus.tsv`, `plasmids_deeparg.tsv`, `plasmids_rgi.tsv`: antimicrobial resistance calls from [AMRFinderPlus](https://github.com/ncbi/amr), [DeepARG](https://github.com/gaarangoa/deeparg) and [RGI](https://github.com/arpcard/rgi) (DeepARG and RGI in [hAMRonization](https://github.com/pha4ge/hAMRonization) format), one file per tool that was run.
        - `integrated_plasmids.gff`: GFF with the AMR annotations merged in.
      - `mobsuite-typer/`: results of [MOB-suite `mob_typer`](https://github.com/phac-nml/mob-suite#mob-typer).
        - `plasmids_report.txt`: per-plasmid typing report, including predicted mobility.
        - `plasmids_biomarker_report.txt`: replicon, relaxase, mate-pair formation and oriT biomarkers found on each plasmid.
        - `plasmids_mge_report.txt`: other mobile genetic elements found on each plasmid.
      - `plasquid/`: predictions from [plaSquid](https://github.com/mgimenez720/plaSquid).
        - `final_report_per_contig.tsv`: plaSquid evidence summarised per plasmid.
        - `final_report_per_protein.tsv`: replication initiator protein (RIP) domain, MOB group and Inc group for each protein with a hit.
        - `mobility_classification.tsv`: mobility class assigned to each plasmid from plaSquid evidence.
        - `mobility_stats_base.json`: number of proteins with plaSquid hits, in total and for each evidence type.
        - `evidence/` [`--save_intermediates`]: raw plaSquid search candidates (`mobilisation_candidates.tsv`, `replication_initiator_proteins.tsv`, `rna_candidates.tsv`, `incompatibility_candidates.tsv`).
    - `protein_clusters_mmseqs/`: representative proteins clustered with [MMseqs2](https://github.com/soedinglab/MMseqs2) `linclust` at `--mmseqs_id_threshold` identity and `--mmseqs_cov_threshold` coverage; not produced with `--skip_mmseqs`.
      - `protein_catalogue-<identity>.tsv`: MMseqs2 clusters, one line per protein (`representative<TAB>member`); `<identity>` is the identity threshold in percent (90 by default).
      - `plasmids_cluster_size_distribution.tsv`/`.png`, `plasmids_cluster_rank_abundance.png`, `plasmids_top_functions.tsv`/`.png`, `plasmids_cluster_function_purity.tsv`/`.png`, `plasmids_clustering_stats.tsv`: the same plots and statistics as for viral phams, computed on the MMseqs2 clusters (functions taken from the protein FASTA headers).

</details>

Plasmid sequences are pooled and clustered, and one representative per cluster is carried forward for annotation; its results are collected under `cluster_representatives/`. The representatives are annotated for AMR genes (AMRFinderPlus, DeepARG, RGI), typed with MOB-suite, searched with plaSquid for replication initiator proteins, MOB groups and incompatibility groups, and their proteins are clustered with MMseqs2. The genome (MAG) each plasmid was found in is treated as its host.

## Sankey tables

Every Sankey plot (`*_sankey.html`) is published with the table it is drawn from, under the same name ending in `.tsv`. One row per link (flow) of the plot:

| Column           | Description                                                                                                                                                 |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `source_level`   | Taxonomic level of the node the link starts from (`root` for the first link).                                                                               |
| `source`         | Name of that node (`All sequences` for the root).                                                                                                           |
| `target_level`   | Taxonomic level of the node the link goes to.                                                                                                               |
| `target`         | Name of that node. Missing levels are named `unclassified_<level>_<parent>`; in reduced plots, taxa outside the most frequent ones are merged into `Other`. |
| `target_lineage` | Lineage of the target node from the top level down, separated by `;` (`Other` for the merged node).                                                         |
| `sequences`      | Number of sequences that flow through the link.                                                                                                             |

Rows are ordered by level, then by decreasing number of sequences. The numbers of the links leaving `All sequences` add up to the number of sequences in the plot.

## Catalogue summary

<details markdown="1">
<summary>Output files</summary>

- `catalogue.json`: summary counts for the whole run.
- `README.md`: description of the catalogue, ready to publish with it (see below).

</details>

`README.md` contains a summary of the catalogue (numbers from `catalogue.json`, the number of studies and the biomes the sequences came from, and the pipeline version), the tools and annotations that were run with their versions, a short description of how the catalogue was built, statistics of the metadata tables (records per `Source_of_prediction`, `Source` and `checkv_quality`; minimum, maximum, median and mean of `completeness` and `contamination`; and the number of `missing`, `NA` and `not-provided` values per column), and links to the pipeline documentation (this page, [methods](methods.md), [databases](databases.md), [citations](citations.md) and [questions and answers](faq.md)). The tools listed follow the run options, so skipped steps are left out. The title section is set with `--catalogue_name`, `--catalogue_version`, `--catalogue_website_url` and `--source_catalogues` (comma-separated URLs); without them the README gets a generic title. To change the title after a run, run `bin/generate_catalogue_readme.py --results-dir <outdir>` with the new values.

`catalogue.json` contains the following fields:

```text
{
  "total_sequences":                   number of input viral sequences, prophages and plasmids (rows of additional_data/rename_mapfile.tsv)
  "duplicate_sequences":               number of identical copies merged into another record (filter_reason "duplicate")
  "deduplicated_sequences":            number of unique sequences after deduplication, before QC (rows of additional_data/catalogue_filtered_metadata.tsv)
  "rrna_excluded_sequences":           number of viral sequences and prophages removed for carrying rRNA genes (filter_reason "rrna")
  "not_determined_excluded_sequences": number of viral sequences and prophages removed for an undetermined CheckV quality with no viral genes (filter_reason "not_determined")
  "qc_excluded_sequences":             number of sequences removed at the QC step (rrna + not_determined; duplicates not included)
  "unique_sequences":                  number of viral sequences, prophages and plasmids after QC (in the catalogue)
  "viral_sequences":              number of viral sequences after QC
  "plasmids":                     number of plasmids after QC
  "prophages":                    number of prophages after QC
  "number_of_biomes":             number of unique biomes in the input samplesheet
  "viral_clusters":               number of viral clusters (= cluster representatives)
  "plasmid_clusters":             number of plasmid clusters (= cluster representatives)
  "total_proteins_viruses":       number of proteins predicted on viral sequences and prophages
  "total_proteins_plasmids":      number of proteins predicted on plasmids
  "total_proteins_viruses_reps":  number of proteins predicted on viral cluster representatives
  "total_proteins_plasmids_reps": number of proteins predicted on plasmid cluster representatives
}
```

The sequence counts add up: `total_sequences` = `duplicate_sequences` + `deduplicated_sequences`; `deduplicated_sequences` = `qc_excluded_sequences` + `unique_sequences`; `qc_excluded_sequences` = `rrna_excluded_sequences` + `not_determined_excluded_sequences`; and `unique_sequences` = `viral_sequences` + `prophages` + `plasmids`. The rows of `additional_data/catalogue_excluded_records_metadata.tsv` are `duplicate_sequences` + `qc_excluded_sequences`.

## Additional data

Intermediate files produced while the inputs (from the samplesheet and, optionally, `--third_party_input`) are combined, quality-checked and split by sequence type. Files marked [`--save_intermediates`] are only published when the pipeline is run with `--save_intermediates`; all others are always published.

<details markdown="1">
<summary>Output files</summary>

- `additional_data/`
  - `rename_mapfile.tsv`: mapping between the original sequence names and the identifiers assigned by the pipeline.
  - `catalogue_filtered_metadata.tsv`: metadata for all sequences that passed QC filtering.
  - `catalogue_excluded_records_metadata.tsv`: records excluded for low quality, with the reason for exclusion.
  - `rename_contigs/`: input FASTA and GFF files combined across all samples, with unique catalogue-wide identifiers (`combined.fna`, `combined.gff`), and the mapping back to the original sequence names, biomes and types (`combined.tsv`).
  - `rename/` [`--save_intermediates`]: renamed `*.fna`, `*.faa` and `*.gff` files.
  - `viruses_checkv_report.tsv` [`--save_intermediates`]: [CheckV](https://bitbucket.org/berkeleylab/checkv) quality assessment for each sequence: completeness, contamination, provirus status and quality tier.
  - `barrnap/` [`--save_intermediates`]: rRNA gene predictions on the combined sequences (`combined_bac.gff`); skipped when `--skip_rrna_detection` is used.
  - `choose_sequences/` [`--save_intermediates`]: the sequences that passed QC filtering, with their metadata (`combined_filtered.tsv`, `combined_filtered.fna`, `combined_filtered.gff`).

</details>

Each input sequence is given a stable catalogue identifier (`MGYV*` by default; configurable with `--start_accession`/`--end_accession`), so that downstream steps and file names do not depend on the original sample naming; `rename_mapfile.tsv` maps these back to the original names. CheckV and barrnap are run on the renamed sequences. The quality filter then removes low-quality sequences (for example, sequences with no detected viral genes), listed in `catalogue_excluded_records_metadata.tsv`, and splits the remaining sequences into the virus/prophage and plasmid sets used by the [Viruses](#viruses) and [Plasmids](#plasmids) steps above.

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reformatted samplesheet used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used for the run: `params.json`.
  - Collated software versions: `metaviraverse_software_mqc_versions.yml`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) generates reports on how the pipeline ran. Use them to troubleshoot failures and to check launch commands, run times and resource usage.

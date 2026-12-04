/* NF-CORE */
include { HTSLIB_BGZIPTABIX } from '../../modules/nf-core/htslib/bgziptabix/main'

/* LOCAL */
include { GFF_MAPPING } from '../../modules/local/gff_mapping.nf'


workflow GFF_MAPPING_COMPRESSION_AND_INDEXING {
    take:
    ch_gff_inputs // tuple(meta, mobilome_gff, genes_gff, contig_map, combined_report, user_proteins)

    main:
    /*
     * This subworkflow generates GFF files using the gff_mapping module. It then compresses
     * and indexes them, together with the mobilome GFF from INTEGRATOR. These files enable
     * rendering GFFs in genome browsers such as JBrowse 2.
     *
     * Each GFF is bgzipped once, then indexed twice:
     * - .gz.gzi index: enables efficient random access to bgzipped GFF files
     * - .gz.csi index: genomic region index optimized for large contigs and metagenomes
    */

    ch_versions = Channel.empty()

    // Run GFF_MAPPING to create the three uncompressed GFF files
    GFF_MAPPING(ch_gff_inputs)
    ch_versions = ch_versions.mix(GFF_MAPPING.out.versions)

    // The mobilome GFF from INTEGRATOR is already sorted and uncompressed
    def ch_gffs = ch_gff_inputs.map { row -> tuple(row[0], row[1]) }
        .mix(
            GFF_MAPPING.out.mobilome_clean_gff,
            GFF_MAPPING.out.mobilome_extra_gff,
            GFF_MAPPING.out.mobilome_full_gff,
        )

    HTSLIB_BGZIPTABIX(
        // No existing index to link and no tabix regions file
        ch_gffs.map { meta, gff -> tuple(meta, gff, [], []) },
        "compress", // action
        true,       // make_index
        "gff",      // out_ext, the output is {prefix}.gff.gz
    )
    ch_versions = ch_versions.mix(HTSLIB_BGZIPTABIX.out.versions)

    emit:
    versions = ch_versions
}

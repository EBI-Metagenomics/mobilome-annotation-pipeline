/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ebi-metagenomics/mobilome-annotation-pipeline
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/ebi-metagenomics/mobilome-annotation-pipeline
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MOBILOMEANNOTATION } from './workflows/mobilomeannotation'
include { DOWNLOAD_DATABASES } from './subworkflows/local/download_databases'

//
// WORKFLOW: Run main ebi-metagenomics/mobilome-annotation-pipeline analysis pipeline
//
workflow EBIMETAGENOMICS {
    MOBILOMEANNOTATION()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN ALL WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    if (params.download_dbs) {
        DOWNLOAD_DATABASES()

        // Captured here because `params`, `workflow` and `log` resolve to null inside the
        // onComplete handler when it is registered from within the entry workflow.
        def db_dir = params.download_dbs
        def genomad_version = params.genomad_db_version
        def checkv_version  = params.checkv_db_version
        def wf     = workflow
        def logger = log

        workflow.onComplete {
            if (wf.success) {
                logger.info """
                ============================================================
                 Database download complete!
                 Add the following block to your config file (e.g. my_paths.config)
                 and pass it with: nextflow run ... -c my_paths.config
                ============================================================
                params {
                    // Mobilome databases
                    genomad_db                   = "${db_dir}/genomad/genomad_db_v${genomad_version}"
                    checkv_db                    = "${db_dir}/checkV/checkv-db-v${checkv_version}"
                    icefinder_macsyfinder_models = "${db_dir}/icefinder2/icf2_dbs/macsydata"
                    icefinder_hmm_models         = "${db_dir}/icefinder2/icf2_dbs/icehmm/icescan.hmm"
                    icefinder_prokka_uniprot_db  = "${db_dir}/icefinder2/icf2_dbs/icefinder_prokka_uniprot"

                    // PATHOFACT2
                    pathofact_models             = "${db_dir}/pathofact"
                    virulencefactors_db          = "${db_dir}/virulence/VFDB_setB_pro.dmnd"
                    ncbi_cdd                     = "${db_dir}/localcdsearch/database"

                    // AMR
                    amrfinderplus_db             = "${db_dir}/amrfinderplus/amrfinderdb"
                    deeparg_db                   = "${db_dir}/deeparg/db"
                    rgi_db                       = "${db_dir}/rgi/card_database_processed"

                    // BGC
                    antismash_db                 = "${db_dir}/antismash/antismash_db"
                }
                ============================================================
                """.stripIndent()
            }
        }
    } else {
        EBIMETAGENOMICS()
    }
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

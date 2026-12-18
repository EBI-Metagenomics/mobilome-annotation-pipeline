include { DB_DOWNLOAD_ICEFINDER2                } from '../../modules/local/db_download_icefinder2'
include { ZENODO_DOWNLOAD as ZENODO_DOWNLOAD_GENOMAD   } from '../../modules/local/zenodo_download'
include { ZENODO_DOWNLOAD as ZENODO_DOWNLOAD_PATHOFACT } from '../../modules/local/zenodo_download'
include { UNTAR as UNTAR_GENOMAD                 } from '../../modules/nf-core/untar/main'
include { CHECKV_DOWNLOADDATABASE               } from '../../modules/nf-core/checkv/downloaddatabase/main'
include { DIAMOND_MAKEDB                        } from '../../modules/nf-core/diamond/makedb/main'
include { DB_UNTAR_AMRFINDERPLUS                } from '../../modules/local/db_untar_amrfinderplus'
include { DB_UNTAR_PATHOFACT                    } from '../../modules/local/db_untar_pathofact'
include { AMRFINDERPLUS_UPDATE                  } from '../../modules/nf-core/amrfinderplus/update/main'
include { DEEPARG_DOWNLOADDATA                  } from '../../modules/nf-core/deeparg/downloaddata/main'
include { ANTISMASH_ANTISMASHDOWNLOADDATABASES  } from '../../modules/nf-core/antismash/antismashdownloaddatabases/main'
include { LOCALCDSEARCH_DOWNLOAD                } from '../../modules/nf-core/localcdsearch/download/main'
include { RGI_DOWNLOADDB                        } from '../../modules/ebi-metagenomics/rgi/downloaddb/main'
include { RGI_CARDANNOTATION                    } from '../../modules/nf-core/rgi/cardannotation/main'

workflow DOWNLOAD_DATABASES {
    main:

    // geNomad DB is pinned to a Zenodo record (file index set in conf/download_dbs.config)
    ZENODO_DOWNLOAD_GENOMAD(Channel.of([[id: 'genomad'], params.genomad_zenodo_id, "genomad_db_v${params.genomad_db_version}.tar.gz"]))
    UNTAR_GENOMAD(ZENODO_DOWNLOAD_GENOMAD.out.file)
    DB_DOWNLOAD_ICEFINDER2(params.icefinder2_db_url)
    CHECKV_DOWNLOADDATABASE()
    // Nextflow stages the remote FASTA itself: the diamond container ships no curl.
    // meta.id doubles as the DB prefix, giving VFDB_setB_pro.dmnd.
    // The VFDB server can answer automated requests with an HTML bot-check page instead of
    // the file. Check the gzip magic bytes, so the run stops with a clear message.
    def ch_vfdb = Channel.of([[id: 'VFDB_setB_pro'], file(params.vfdb_url)])
        .map { meta, fasta ->
            if (fasta.name.endsWith('.gz')) {
                def magic = fasta.withInputStream { stream -> [stream.read(), stream.read()] }
                if (magic != [0x1f, 0x8b]) {
                    error("The VFDB file from '${params.vfdb_url}' is not gzip (the server probably sent an HTML page). " +
                        "Download VFDB_setB_pro.fas.gz in a web browser and pass its local path with --vfdb_url.")
                }
            }
            tuple(meta, fasta)
        }
    DIAMOND_MAKEDB(
        ch_vfdb,
        [],
        [],
        []
    )
    ZENODO_DOWNLOAD_PATHOFACT(Channel.of([[id: 'pathofact'], params.pathofact_zenodo_id, 'Models.tar.gz']))
    DB_UNTAR_PATHOFACT(ZENODO_DOWNLOAD_PATHOFACT.out.file.map { _meta, tarball -> tarball })
    LOCALCDSEARCH_DOWNLOAD(Channel.of(['cdd']))
    AMRFINDERPLUS_UPDATE()
    DB_UNTAR_AMRFINDERPLUS(AMRFINDERPLUS_UPDATE.out.db)
    DEEPARG_DOWNLOADDATA()
    // RGI_MAIN needs the annotated database, not the bare card.json, so run the
    // annotation step here and publish its output as the rgi_db directory.
    RGI_DOWNLOADDB()
    RGI_CARDANNOTATION(RGI_DOWNLOADDB.out.card_json)
    ANTISMASH_ANTISMASHDOWNLOADDATABASES()
}

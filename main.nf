#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/clipseq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/clipseq
    Website: https://nf-co.re/clipseq
    Slack  : https://nfcore.slack.com/channels/clipseq
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

// Types for the pipeline parameters. Defaults live in nextflow.config (and conf/logic.config
// for the run_* stage flags); declaring the types here makes Nextflow convert command-line
// values such as `--run_dedup false` to Boolean instead of leaving them as truthy strings.
// `help` is deliberately undeclared because it accepts either a Boolean or a parameter name.
params {
    // Trimming options
    umitools_extract_method : String
    extra_trimgalore_args   : String
    min_trimmed_reads       : Integer

    // UMI options
    umitools_dedup_stats     : Boolean
    umitools_umi_separator   : String
    umitools_bc_pattern2     : String? = null
    umitools_bc_pattern      : String? = null
    umitools_grouping_method : String
    umi_discard_read         : Integer? = null
    encode_eclip             : Boolean

    // Input/output options
    input         : String? = null
    outdir        : String
    email         : String? = null
    multiqc_title : String? = null
    source        : String

    // Reference genome options
    genome                        : String? = null
    fasta                         : String? = null
    regions_gtf                   : String? = null
    star_params                   : String
    regions_filt_gtf              : String? = null
    rDNA_fasta                    : String? = null
    regions_resolved_gtf_genic    : String? = null
    filtered_gtf                  : String? = null
    representative_transcript_fai : String? = null
    fasta_fai                     : String? = null
    genome_index                  : String? = null
    rDNA_fasta_fai                : String? = null
    seg_resolved_gtf              : String? = null
    gtf                           : String? = null
    representative_transcript_gtf : String? = null
    representative_transcript     : String? = null
    rDNA_chrom_sizes              : String? = null
    seg_resolved_gtf_genic        : String? = null
    genome_chrom_sizes            : String? = null
    seg_filt_gtf                  : String? = null
    rDNA_genome_index             : String? = null
    seg_gtf                       : String? = null
    regions_resolved_gtf          : String? = null
    bowtie_params                 : String
    igenomes_base                 : String
    igenomes_ignore               : Boolean
    skip_filter_gtf               : Boolean
    rpt_annotation_gtf            : String? = null
    tetranscripts_gtf             : String? = null
    tetranscripts_params          : String? = null
    tetranscripts_conditions      : String? = null
    telescope_params              : String
    tRNA_summary_params           : String? = null
    bowtie_params_k1              : String

    // Output options
    save_trimmed          : Boolean
    save_align_intermed   : Boolean
    save_unaligned_output : Boolean
    save_reference        : Boolean
    save_unaligned        : Boolean

    // Logic options
    debug               : Boolean
    skip_fastqc         : Boolean
    skip_trimming       : Boolean
    skip_umi_extract    : Boolean
    save_umi_intermeds  : Boolean
    skip_transcriptome  : Boolean
    skip_deseq2_qc      : Boolean
    run_rDNA_summary    : Boolean
    run_te              : Boolean
    run_tRNA_summary    : Boolean
    peakcaller          : String
    clippy_params       : String
    icount_sigxl_params : String
    icount_peaks_params : String
    paraclu_minValue    : Integer
    pureclip_params     : String
    consensus_peak      : Boolean
    peka_params         : String
    only_input          : Boolean
    only_genome         : Boolean
    only_preprocessing  : Boolean
    only_alignment      : Boolean
    only_filtering      : Boolean
    only_dedup          : Boolean
    only_crosslinks     : Boolean
    only_peakcalling    : Boolean
    run_input_check     : Boolean
    run_genome_prep     : Boolean
    run_preprocessing   : Boolean
    run_alignment       : Boolean
    run_filtering       : Boolean
    run_dedup           : Boolean
    run_crosslinking    : Boolean
    run_peakcalling     : Boolean
    run_peka            : Boolean
    run_reporting       : Boolean

    // Institutional config options
    custom_config_version      : String
    custom_config_base         : String
    config_profile_name        : String? = null
    config_profile_description : String? = null
    config_profile_contact     : String? = null
    config_profile_url         : String? = null

    // Generic options
    version                     : Boolean
    publish_dir_mode            : String
    email_on_fail               : String? = null
    plaintext_email             : Boolean
    max_multiqc_email_size      : String
    monochrome_logs             : Boolean
    hook_url                    : String? = null
    multiqc_config              : String? = null
    multiqc_logo                : String? = null
    multiqc_methods_description : String? = null
    tracedir                    : String
    validate_params             : Boolean
    show_hidden_params          : Boolean
    help_full                   : Boolean
    show_hidden                 : Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CLIPSEQ } from './workflows/clipseq'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_clipseq_pipeline'

//
// WORKFLOW: Run main nf-core/clipseq analysis pipeline
//
workflow NFCORE_CLIPSEQ {
    take:
    references
    stages
    options
    reporting

    main:
    CLIPSEQ (
        references,
        stages,
        options,
        reporting
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN ALL WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Execute a single named workflow for the pipeline
// See: https://github.com/nf-core/rnaseq/issues/619
//
workflow {
    main:
    // Params are read only here and passed down as inputs
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.help,
        params.help_full,
        params.show_hidden || params.show_hidden_params,
        args,
        params.outdir,
        params.input,
        params.genome,
        params.genomes,
        // Only read under awsbatch, where the profile defines these params
        workflow.profile.contains('awsbatch') ? [queue: params.awsqueue, region: params.awsregion] : [:]
    )

    def references = [
        fasta                         : params.fasta,
        fasta_fai                     : params.fasta_fai,
        rDNA_fasta                    : params.rDNA_fasta,
        rDNA_fasta_fai                : params.rDNA_fasta_fai,
        gtf                           : params.gtf,
        genome_index                  : params.genome_index,
        rDNA_genome_index             : params.rDNA_genome_index,
        genome_chrom_sizes            : params.genome_chrom_sizes,
        rDNA_chrom_sizes              : params.rDNA_chrom_sizes,
        representative_transcript     : params.representative_transcript,
        representative_transcript_fai : params.representative_transcript_fai,
        representative_transcript_gtf : params.representative_transcript_gtf,
        filtered_gtf                  : params.filtered_gtf,
        seg_gtf                       : params.seg_gtf,
        regions_gtf                   : params.regions_gtf,
        regions_filt_gtf              : params.regions_filt_gtf,
        regions_resolved_gtf          : params.regions_resolved_gtf,
        rpt_annotation_gtf            : params.rpt_annotation_gtf,
        tetranscripts_gtf             : params.tetranscripts_gtf
    ]

    def stages = [
        run_input_check    : params.run_input_check,
        run_genome_prep    : params.run_genome_prep,
        run_preprocessing  : params.run_preprocessing,
        run_alignment      : params.run_alignment,
        run_filtering      : params.run_filtering,
        run_dedup          : params.run_dedup,
        run_crosslinking   : params.run_crosslinking,
        run_peakcalling    : params.run_peakcalling,
        run_peka           : params.run_peka,
        run_reporting      : params.run_reporting,
        run_rDNA_summary   : params.run_rDNA_summary,
        run_tRNA_summary   : params.run_tRNA_summary,
        run_te             : params.run_te,
        skip_fastqc        : params.skip_fastqc,
        skip_trimming      : params.skip_trimming,
        skip_umi_extract   : params.skip_umi_extract,
        skip_filter_gtf    : params.skip_filter_gtf,
        skip_transcriptome : params.skip_transcriptome,
        skip_deseq2_qc     : params.skip_deseq2_qc,
        encode_eclip       : params.encode_eclip,
        consensus_peak     : params.consensus_peak
    ]

    def options = [
        input                    : params.input,
        source                   : params.source,
        peakcaller               : params.peakcaller,
        paraclu_minValue         : params.paraclu_minValue,
        min_trimmed_reads        : params.min_trimmed_reads,
        umi_discard_read         : params.umi_discard_read,
        tetranscripts_conditions : params.tetranscripts_conditions
    ]

    def reporting = [
        outdir                      : params.outdir,
        multiqc_config              : params.multiqc_config,
        multiqc_logo                : params.multiqc_logo,
        multiqc_methods_description : params.multiqc_methods_description,
        email                       : params.email,
        email_on_fail               : params.email_on_fail,
        plaintext_email             : params.plaintext_email,
        monochrome_logs             : params.monochrome_logs,
        hook_url                    : params.hook_url
    ]

    NFCORE_CLIPSEQ (
        references,
        stages,
        options,
        reporting
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

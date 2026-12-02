/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                                   } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap                          } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                      } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML                    } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText                    } from '../subworkflows/local/utils_nfcore_amplicon-nf_pipeline'
include { getPipelineVersion                        } from '../subworkflows/local/utils_nfcore_amplicon-nf_pipeline'
include { nonDefaultParamsText                      } from '../subworkflows/local/utils_nfcore_amplicon-nf_pipeline'

include { ONT_ASSEMBLY                              } from '../subworkflows/local/ont_assembly/main'
include { ILLUMINA_ASSEMBLY                         } from '../subworkflows/local/illumina_assembly/main'
include { RUN_NEXTCLADE                             } from '../subworkflows/local/run_nextclade'

include { SAMTOOLS_COVERAGE                         } from '../modules/nf-core/samtools/coverage/main'
include { SEQKIT_REPLACE as SEQKIT_REPLACE_ONT      } from '../modules/nf-core/seqkit/replace/main'
include { SEQKIT_REPLACE as SEQKIT_REPLACE_ILLUMINA } from '../modules/nf-core/seqkit/replace/main'
include { MAFFT_ALIGN                               } from '../modules/nf-core/mafft/align/main'
include { SEQKIT_GREP as SEQKIT_GREP_FASTAS         } from '../modules/nf-core/seqkit/grep/main'
include { SEQKIT_GREP as SEQKIT_GREP_REFS           } from '../modules/nf-core/seqkit/grep/main'
include { FIND_CONCATENATE                          } from '../modules/nf-core/find/concatenate/main'

include { GENERATE_SAMPLE_REPORT                    } from '../modules/local/generate_sample_report/main'
include { GENERATE_RUN_REPORT                       } from '../modules/local/generate_run_report/main'
include { DEACON_FETCH                              } from '../modules/local/deacon/fetch/main'
include { DEACON_FILTER                             } from '../modules/local/deacon/filter/main'
include { PATHOPLEXUS_SAMPLE                        } from '../modules/local/pathoplexus/sample/main'
include { PATHOPLEXUS_TEMPLATE                      } from '../modules/local/pathoplexus/template/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AMPLICON_NF {
    take:
    ch_samplesheet              // channel: samplesheet read in from --input
    ch_store_directory          // channel: store directory read in from --store_dir
    multiqc_config              // string: path to custom MultiQC config (optional)
    multiqc_logo                // string: path to custom MultiQC logo (optional)
    multiqc_methods_description // string: path to custom MultiQC methods description (optional)
    outdir                      // string: output directory

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    // Pipeline version with the exact commit (e.g. 0.12.0-g44f4001[-dirty]), recorded in the reports and Pathoplexus template
    def pipeline_version = getPipelineVersion()

    ch_input = ch_samplesheet.branch { meta, _fastq_directory, _fastq_1, _fastq_2 ->
        nanopore: meta.platform == "nanopore"
        illumina: meta.platform == "illumina"
    }

    if (params.read_directory) {
        //
        // Illumina file fuzzy matching from read_directory
        //
        read_directory = file(params.read_directory, checkIfExists: true)

        ch_illumina_missing_files = ch_input.illumina
            .filter { _meta, _fastq_dir, fastq_1, fastq_2 ->
                !fastq_1 || !fastq_2
            }
            .map { meta, _fastq_dir, _fastq_1, _fastq_2 ->
                [meta.id, meta]
            }

        // Find Illumina file names from the fastq_directory, then get rid of the sample suffix (e.g. _S1) from the file names so it'll match the sample names in the samplesheet.
        ch_file_pairs = channel.fromFilePairs(
                "${read_directory}/*_R{1,2}*.fastq.gz",
                size: 2,
                type: "file",
                followLinks: true,
                maxDepth: 1,
            )
            .map { common_key, file_pair ->
                [common_key.replaceAll("_L00.\$", "").replaceAll("_S.\$", ""), file_pair[0], file_pair[1]]
            }

        ch_fuzzy_matched_illumina = ch_illumina_missing_files
            .join(ch_file_pairs, failOnDuplicate: true)
            .map { _sample_name, meta, fastq_1, fastq_2 ->
                [meta, fastq_1, fastq_2]
            }

        //
        // ONT file fuzzy matching from read_directory, explicit fastq_directory / fastq_1 paths always take precedence over barcode matching
        //
        ch_nanopore_fuzzy_match = ch_input.nanopore
            .filter { meta, fastq_dir, fastq_1, _fastq_2 ->
                !fastq_dir && !fastq_1 && meta.barcode
            }
            .map { meta, _fastq_dir, _fastq_1, _fastq_2 ->
                [meta, file("${read_directory}/${meta.barcode}/", checkIfExists: true)]
            }

        // Mix in the fuzzy matched Nanopore files with the well behaved samplesheet entries (a directory of FASTQs or a single FASTQ file).
        ch_nanopore_input = ch_input.nanopore
            .filter { _meta, fastq_dir, fastq_1, _fastq_2 ->
                fastq_dir || fastq_1
            }
            .map { meta, fastq_dir, fastq_1, _fastq_2 ->
                [meta, fastq_dir ?: fastq_1]
            }
            .mix(ch_nanopore_fuzzy_match)

        // Mix in the fuzzy matched Illumina files with the well behaved samplesheet entries.
        ch_illumina_input = ch_input.illumina
            .filter { _meta, _fastq_dir, fastq_1, fastq_2 ->
                fastq_1 && fastq_2
            }
            .map { meta, _fastq_dir, fastq_1, fastq_2 ->
                [meta, fastq_1, fastq_2]
            }
            .mix(ch_fuzzy_matched_illumina)
    }
    else {
        ch_nanopore_input = ch_input.nanopore
            .filter { _meta, fastq_dir, fastq_1, _fastq_2 ->
                fastq_dir || fastq_1
            }
            .map { meta, fastq_dir, fastq_1, _fastq_2 ->
                [meta, fastq_dir ?: fastq_1]
            }

        ch_illumina_input = ch_input.illumina
            .filter { _meta, _fastq_dir, fastq_1, fastq_2 ->
                fastq_1 && fastq_2
            }
            .map { meta, _fastq_dir, fastq_1, fastq_2 ->
                [meta, fastq_1, fastq_2]
            }
    }

    // If there's no work to do, produce an informative error message stating the possible causes.
    ch_nanopore_input
        .mix(ch_illumina_input)
        .ifEmpty {
            error(
                """
                No valid input found. Please check the following:

                1) If you are using implicit (fuzzy) input matching, ensure you are providing the `--read_directory` parameter and that the directory structure / file naming conventions are compatible with the expected patterns as described in https://github.com/artic-network/amplicon-nf/blob/main/docs/usage.md, this is crucial for successful file matching. This is the most common cause of this error being raised.

                2) The samplesheet provided via --input is not empty.
                """
            )
        }
        .filter { it != null }

    //
    // Host read removal with Deacon (before guppyplex / fastp) - on by default
    //
    // Deacon version for the Pathoplexus dehostingMethod field (empty when dehosting is skipped)
    ch_deacon_version = channel.value('')
    ch_deacon_args = channel.value('')
    if (!params.skip_dehosting) {
        if (file(params.dehosting_index).exists()) {
            ch_deacon_index = file(params.dehosting_index)
        }
        else {
            DEACON_FETCH(ch_store_directory, params.dehosting_index)
            // Wait on the fetch, but point at the real store_dir path (not the fetch task's staged symlink)
            ch_deacon_index = DEACON_FETCH.out.store_directory.map { _store_dir ->
                file("${params.store_dir}/amplicon-nf/deacon/${params.dehosting_index}.idx", checkIfExists: true)
            }
        }

        DEACON_FILTER(
            ch_nanopore_input.mix(
                ch_illumina_input.map { meta, fastq_1, fastq_2 -> [meta, [fastq_1, fastq_2]] }
            ),
            ch_deacon_index,
        )

        // ONT: single dehosted FASTQ -> guppyplex | Illumina: glob output is sorted, so [_R1, _R2]
        ch_nanopore_input = DEACON_FILTER.out.fastq.filter { meta, _fastq -> meta.platform == "nanopore" }
        ch_illumina_input = DEACON_FILTER.out.fastq
            .filter { meta, _fastq -> meta.platform == "illumina" }
            .map { meta, fastq -> [meta, fastq[0], fastq[1]] }

        ch_deacon_version = DEACON_FILTER.out.versions_deacon
            .first()
            .map { _process, _tool, version -> version }
        ch_deacon_args = DEACON_FILTER.out.args.first()
    }

    //
    // Generate virus assemblies
    //
    ONT_ASSEMBLY(
        ch_nanopore_input,
        ch_store_directory,
    )

    SEQKIT_REPLACE_ONT(ONT_ASSEMBLY.out.consensus_fasta)

    ILLUMINA_ASSEMBLY(
        ch_illumina_input,
        ch_store_directory,
    )

    SEQKIT_REPLACE_ILLUMINA(ILLUMINA_ASSEMBLY.out.consensus_fasta)

    ch_multiqc_files = ch_multiqc_files.mix(ILLUMINA_ASSEMBLY.out.fastp_json.map { _meta, json -> json })
    ch_multiqc_files = ch_multiqc_files.mix(ILLUMINA_ASSEMBLY.out.fastqc_raw_zip.map { _meta, zip -> zip })
    ch_multiqc_files = ch_multiqc_files.mix(ILLUMINA_ASSEMBLY.out.fastqc_trim_zip.map { _meta, zip -> zip })

    ch_reheadered_consensus_fasta = SEQKIT_REPLACE_ILLUMINA.out.fastx.mix(
        SEQKIT_REPLACE_ONT.out.fastx
    )

    //
    // Run nextclade - optional
    //
    if (params.nextclade) {

        RUN_NEXTCLADE(ch_reheadered_consensus_fasta)
        ch_versions = ch_versions.mix(RUN_NEXTCLADE.out.versions)

        ch_nextclade_tsv = RUN_NEXTCLADE.out.tsv
            .map { meta, tsv ->
                [
                    meta.subMap("scheme", "custom_scheme", "custom_scheme_name"),
                    tsv,
                ]
            }
            .groupTuple()
    }

    //
    // Generate report for each sample
    //
    ch_primertrimmed_bam = ONT_ASSEMBLY.out.primertrimmed_normalised_bam.mix(
        ILLUMINA_ASSEMBLY.out.primertrimmed_normalised_bam
    )

    ch_primer_scheme = ONT_ASSEMBLY.out.primer_scheme.mix(
        ILLUMINA_ASSEMBLY.out.primer_scheme
    )

    ch_amp_depth_tsv = ONT_ASSEMBLY.out.amplicon_depths.mix(
        ILLUMINA_ASSEMBLY.out.amplicon_depths
    )

    ch_pre_norm_coverage = ONT_ASSEMBLY.out.pre_normalisation_coverage.mix(
        ILLUMINA_ASSEMBLY.out.pre_normalisation_coverage
    )

    ch_post_norm_coverage = ONT_ASSEMBLY.out.post_normalisation_coverage.mix(
        ILLUMINA_ASSEMBLY.out.post_normalisation_coverage
    )

    SAMTOOLS_COVERAGE(ch_primertrimmed_bam, [[:], [], []])

    ch_sample_report_input = ch_primer_scheme
        .map { meta, bed, _ref -> [meta, bed] }
        .join(ch_pre_norm_coverage)
        .join(ch_post_norm_coverage, remainder: true)
        .join(ch_amp_depth_tsv)
        .join(SAMTOOLS_COVERAGE.out.coverage)
        .map { meta, bed, pre_norm, post_norm, amp_depth, coverage ->
            [meta, bed, pre_norm, post_norm ?: [], amp_depth, coverage]
        }

    sample_report_template = file(
        "${projectDir}/assets/sample_report_template.html",
        checkIfExists: true
    )
    run_report_template = file(
        "${projectDir}/assets/run_report_template.html",
        checkIfExists: true
    )
    artic_logo_svg = file(
        "${projectDir}/assets/artic-logo-small.svg",
        checkIfExists: true
    )
    bootstrap_bundle_min_js = file(
        "${projectDir}/assets/bootstrap.bundle.min.js",
        checkIfExists: true
    )
    bootstrap_bundle_min_css = file(
        "${projectDir}/assets/bootstrap.min.css",
        checkIfExists: true
    )
    plotly_js = file(
        "${projectDir}/assets/plotly.min.js",
        checkIfExists: true
    )

    GENERATE_SAMPLE_REPORT(
        ch_sample_report_input,
        sample_report_template,
        artic_logo_svg,
        bootstrap_bundle_min_js,
        bootstrap_bundle_min_css,
        plotly_js,
        pipeline_version,
    )
    ch_versions = ch_versions.mix(GENERATE_SAMPLE_REPORT.out.versions.first())

    ch_bed_by_scheme = ch_primer_scheme
        .map { meta, bed, _ref ->
            [
                meta.subMap("scheme", "custom_scheme", "custom_scheme_name"),
                bed,
            ]
        }
        .unique()

    ch_chroms = ch_bed_by_scheme
        .splitCsv(elem: 1, header: false, sep: "\t", strip: true)
        .filter { _meta, bed_row ->
            !bed_row[0].toString().startsWith("#")
        }
        .map { meta, bed_row -> [meta, bed_row[0]] }
        .unique()

    ch_consensus_by_chrom = ch_chroms
        .combine(
            ch_reheadered_consensus_fasta.map { meta, fasta -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), fasta] },
            by: 0
        )
        .map { meta, chrom, fasta ->
            [
                meta + [chrom: chrom] + [id: chrom],
                fasta,
            ]
        }
        .groupTuple()

    FIND_CONCATENATE(ch_consensus_by_chrom)

    SEQKIT_GREP_FASTAS(FIND_CONCATENATE.out.file_out, [])

    if (params.primer_mismatch_plot) {

        ch_refs_per_chrom = ch_chroms
            .combine(ch_primer_scheme.map { meta, _bed, ref -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), ref] }, by: 0)
            .map { meta, chrom, ref -> [meta + [chrom: chrom, id: chrom], ref] }

        SEQKIT_GREP_REFS(ch_refs_per_chrom, [])

        ch_mafft_align_input = SEQKIT_GREP_FASTAS.out.filter
            .join(SEQKIT_GREP_REFS.out.filter)
            .multiMap { meta, fastas, reference ->
                fastas: [meta, fastas]
                reference: [meta, reference]
            }

        MAFFT_ALIGN(ch_mafft_align_input.reference, [[:], []], ch_mafft_align_input.fastas, [[:], []], [[:], []], [[:], []], false)

        ch_msas_by_scheme = MAFFT_ALIGN.out.fas
            .map { meta, msa ->
                [
                    meta.subMap("scheme", "custom_scheme", "custom_scheme_name"),
                    msa,
                ]
            }
            .groupTuple()
    }

    ch_amp_depth_tsvs_by_scheme = ch_amp_depth_tsv
        .map { meta, tsv -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), tsv] }
        .groupTuple()

    ch_pre_norm_tsvs_by_scheme = ch_pre_norm_coverage
        .map { meta, tsv -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), tsv] }
        .groupTuple()

    ch_post_norm_tsvs_by_scheme = ch_post_norm_coverage
        .map { meta, tsv -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), tsv] }
        .groupTuple()

    ch_coverage_tsvs_by_scheme = SAMTOOLS_COVERAGE.out.coverage
        .map { meta, tsv -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), tsv] }
        .groupTuple()

    ch_aligntrim_qc_tsvs_by_scheme = ONT_ASSEMBLY.out.aligntrim_qc_tsvs
        .mix(ILLUMINA_ASSEMBLY.out.aligntrim_qc_tsvs)
        .map { meta, tsv -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), tsv] }
        .groupTuple()

    samplesheet_csv = file("${params.input}", checkIfExists: true)

    // massage optional inputs
    ch_msas_opt = params.primer_mismatch_plot ? ch_msas_by_scheme : channel.empty()
    ch_nextclade_opt = params.nextclade ? ch_nextclade_tsv : channel.empty()

    ch_post_norm_opt = params.normalise_depth ? ch_post_norm_tsvs_by_scheme : channel.empty()

    ch_run_report_input = ch_bed_by_scheme
        .join(ch_pre_norm_tsvs_by_scheme)
        .join(ch_amp_depth_tsvs_by_scheme)
        .join(ch_coverage_tsvs_by_scheme)
        .join(ch_aligntrim_qc_tsvs_by_scheme)
        .join(ch_post_norm_opt, remainder: true)
        .join(ch_msas_opt, remainder: true)
        .join(ch_nextclade_opt, remainder: true)
        .map { meta, bed, pre_norm, amp, cov, aligntrim_qc, post_norm, msas, nc ->
            [
                meta,
                bed,
                pre_norm,
                post_norm ?: [],
                amp,
                cov,
                aligntrim_qc,
                msas ?: [],
                nc ?: [],
                samplesheet_csv,
            ]
        }

    GENERATE_RUN_REPORT(
        ch_run_report_input,
        run_report_template,
        artic_logo_svg,
        bootstrap_bundle_min_js,
        bootstrap_bundle_min_css,
        plotly_js,
        pipeline_version,
    )
    ch_versions = ch_versions.mix(GENERATE_RUN_REPORT.out.versions.first())

    //
    // Pathoplexus submission template (metadata XLSX/TSV, FASTA, dehosted reads) per primer scheme - on by default
    //
    if (!params.skip_pathoplexus_template) {
        if (params.skip_dehosting) {
            log.warn("Pathoplexus template: --skip_dehosting is set, so no raw reads are prepared for Pathoplexus (raw_reads/ and files.rawReads are left out). Set --skip_pathoplexus_template to turn the Pathoplexus template off.")
        }

        // Reads as used for assembly (dehosted unless --skip_dehosting), their headers carry run information
        // Pathoplexus only accepts letters, digits, '_', '.' and '-' in raw read file names, other characters become '_'
        ch_pp_reads = ch_nanopore_input
            .map { meta, reads -> [meta.id, reads] }
            .mix(ch_illumina_input.map { meta, fastq_1, fastq_2 -> [meta.id, [fastq_1, fastq_2]] })
            .map { id, reads ->
                def upload_names = [reads].flatten().collectEntries { f -> [f.name, f.name.replaceAll(/[^A-Za-z0-9_.-]/, '_')] }
                [id, reads, upload_names]
            }

        ch_pp_qc_tsvs = GENERATE_SAMPLE_REPORT.out.sample_qc_tsv
            .map { tsv -> [tsv.name.replace('_amplicon-nf_qc-report.tsv', ''), tsv] }

        // Inner joins only: samples without a consensus (failed assembly) drop out here
        ch_pp_sample_input = ch_reheadered_consensus_fasta
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(ch_primer_scheme.map { meta, bed, _ref -> [meta.id, bed] })
            .join(ch_pp_qc_tsvs)
            .join(ch_pp_reads)
            .map { _id, meta, fasta, bed, qc_tsv, reads, upload_names -> [meta, fasta, bed, qc_tsv, reads, upload_names] }

        PATHOPLEXUS_SAMPLE(
            ch_pp_sample_input,
            pipeline_version,
            nonDefaultParamsText(paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")),
            ch_deacon_version,
            ch_deacon_args,
        )

        PATHOPLEXUS_SAMPLE.out.sample
            .filter { _meta, json, _fasta -> json.text.contains('"excluded": true') }
            .subscribe { meta, _json, _fasta ->
                log.warn("Pathoplexus template: sample ${meta.id} has no called consensus bases and was left out of the Pathoplexus template.")
            }

        PATHOPLEXUS_SAMPLE.out.sample
            .subscribe { meta, json, _fasta ->
                (new groovy.json.JsonSlurper().parseText(json.text).raw_read_warnings ?: []).each { message ->
                    log.warn("Pathoplexus template: sample ${meta.id}: ${message}")
                }
            }

        PATHOPLEXUS_SAMPLE.out.raw_reads
            .join(ch_pp_sample_input.map { meta, _fasta, _bed, _qc_tsv, _reads, upload_names -> [meta, upload_names] })
            .subscribe { meta, _raw_reads, upload_names ->
                upload_names.findAll { original, upload -> original != upload }.each { original, upload ->
                    log.warn("Pathoplexus template: sample ${meta.id} read file ${original} was renamed to ${upload} in raw_reads/, as Pathoplexus file names may only contain letters, digits, '_', '.' and '-'.")
                }
            }

        ch_pp_template_input = PATHOPLEXUS_SAMPLE.out.sample
            .map { meta, json, fasta -> [meta.subMap("scheme", "custom_scheme", "custom_scheme_name"), json, fasta] }
            .groupTuple()

        PATHOPLEXUS_TEMPLATE(
            ch_pp_template_input,
            file("${projectDir}/assets/pathoplexus_template.toml", checkIfExists: true),
            pipeline_version,
        )
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel
        .topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [process[process.lastIndexOf(':') + 1..-1], "  ${tool}: ${version}"]
        }
        .groupTuple(by: 0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'amplicon-nf_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)

    def summary_params = paramsSummaryMap(
        workflow,
        parameters_schema: "nextflow_schema.json"
    )
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml')
    )

    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description)
    )
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true,
        )
    )

    // Pipeline MultiQC config is always applied; a user-supplied --multiqc_config is layered on top
    def multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)]
    if (multiqc_config) {
        multiqc_configs << file(multiqc_config, checkIfExists: true)
    }

    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'amplicon-nf'],
                files,
                multiqc_configs,
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report  = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions        = ch_versions // channel: software versions used in the workflow
    consensus_fasta = ch_reheadered_consensus_fasta // channel: consensus FASTA files
    sample_report   = GENERATE_SAMPLE_REPORT.out.sample_report_html // channel: sample report files
    sample_qc_tsv   = GENERATE_SAMPLE_REPORT.out.sample_qc_tsv // channel: per-sample QC TSV files
}

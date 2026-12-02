//
// Subworkflow with functionality specific to the artic-network/amplicon-nf pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN   } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap        } from 'plugin/nf-schema'
include { samplesheetToList       } from 'plugin/nf-schema'
include { completionEmail         } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary       } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification          } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE   } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {
    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = Channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    def command = "nextflow run artic-network/amplicon-nf -profile <docker/singularity/.../institute> --store_dir <STOREDIR> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN(
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command,
        null,
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    //
    // Create channel from input file provided through params.input
    //

    Channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, fastq_dir, fastq_1, fastq_2 ->
            if (meta.platform == "illumina") {
                if (fastq_dir) {
                    log.warn(
                        "\nWARNING: Sample '${meta.id}' is an Illumina sample but has a 'fastq_directory' value, which will be IGNORED.\n" +
                        "    The Illumina workflow does not support directories of FASTQ files, please provide paired reads in the 'fastq_1' and 'fastq_2' columns\n" +
                        "    (or leave them empty and use --read_directory for fuzzy matching).\n"
                    )
                }
                return [meta + [single_end: false], fastq_dir, fastq_1, fastq_2]
            }
            else {
                if (fastq_dir && fastq_1) {
                    error("\nERROR: SampleSheet Validation Failed\n------------------------------------\nNanopore sample '${meta.id}' provides both 'fastq_directory' and 'fastq_1'. Please provide EITHER a directory of FASTQ files in 'fastq_directory' OR a single FASTQ file in 'fastq_1', not both.\n")
                }
                if (fastq_2) {
                    log.warn(
                        "\nWARNING: Sample '${meta.id}' is a Nanopore sample but has a 'fastq_2' value, which will be IGNORED.\n" +
                        "    Nanopore reads are single-end, please provide them as a directory in 'fastq_directory' or as a single file in 'fastq_1'.\n"
                    )
                }
                return [meta + [single_end: true], fastq_dir, fastq_1, fastq_2]
            }
        }
        .set { ch_samplesheet }

    // Validate that sample IDs are unique in the input samplesheet, I can't believe that JSON schemas don't support this....
    ch_samplesheet
        .map { meta, _fastq_dir, _fastq_1, _fastq_2 ->
            meta.id
        }
        .collect()
        .map { sample_id_list ->
            def n_samples = sample_id_list.size()
            def n_unique_samples = sample_id_list.unique().size()
            if (n_samples != n_unique_samples) {
                error("\nERROR: SampleSheet Validation Failed\n------------------------------------\nMultiple entries for the at least one sample ID were found in the input samplesheet. Please check the input samplesheet and ensure that each sample ID is unique.\n")
            }
        }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {
    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error("Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting")
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect { meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [metas[0], fastqs]
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
        "Tools used in the workflow included:",
        "Fieldbioinformatics (Loman et al.)",
        "bcftools (Li 2011)",
        "bwa (Li 2013)",
        "clair3 (Zheng et al. 2022)",
        "minimap2 (Li 2018)",
        "mafft (Katoh et al. 2002)",
        "pandas (The pandas development team 2025)",
        "pysam (Heger et al.)",
        "cyvcf2 (Pedersen et al. 2017)",
        "samtools (Danecek et al. 2021)",
        "seqtk (Li et al.)",
        "plotly (Plotly Technologies Inc. 2015)",
        "biopython (Cock et al. 2009)",
        "primalbedtools (Kent et al. 2024)",
        "freebayes (Garrison and Marth 2012)",
        "Deacon (Constantinides et al. 2025)",
        "MultiQC (Ewels et al. 2016)",
        ".",
    ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
        "<li>Loman et al., https://github.com/artic-network/fieldbioinformatics</li>",
        "<li>Li H. A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data. Bioinformatics (2011) 27(21) 2987-93.</li>",
        "<li>Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997v2</li>",
        "<li>Zheng, Z., Li, S., Su, J. et al. Symphonizing pileup and full-alignment for deep learning-based long-read variant calling. Nat Comput Sci 2, 797–803 (2022). https://doi.org/10.1038/s43588-022-00387-x</li>",
        "<li>Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics, 34:3094-3100. doi:10.1093/bioinformatics/bty191</li>",
        "<li>Kazutaka Katoh, Kazuharu Misawa, Kei‐ichi Kuma, Takashi Miyata, MAFFT: a novel method for rapid multiple sequence alignment based on fast Fourier transform, Nucleic Acids Research, Volume 30, Issue 14, 15 July 2002, Pages 3059–3066, https://doi.org/10.1093/nar/gkf436</li>",
        "<li>The pandas development team. (2025). pandas-dev/pandas: Pandas (v2.3.0). Zenodo. https://doi.org/10.5281/zenodo.15597513</li>",
        "<li>Heger et al., https://github.com/pysam-developers/pysam</li>",
        "<li>Brent S Pedersen, Aaron R Quinlan, cyvcf2: fast, flexible variant analysis with Python, Bioinformatics, Volume 33, Issue 12, June 2017, Pages 1867–1869, https://doi.org/10.1093/bioinformatics/btx057</li>",
        "<li>Twelve years of SAMtools and BCFtools Petr Danecek, James K Bonfield, Jennifer Liddle, John Marshall, Valeriu Ohan, Martin O Pollard, Andrew Whitwham, Thomas Keane, Shane A McCarthy, Robert M Davies, Heng Li GigaScience, Volume 10, Issue 2, February 2021, giab008, https://doi.org/10.1093/gigascience/giab008</li>",
        "<li>Li et al., https://github.com/lh3/seqtk</li>",
        "<li>Plotly Technologies Inc. (2015). Collaborative data science. Montreal, QC: Plotly Technologies Inc. Retrieved from https://plot.ly</li>",
        "<li>Cock, P.J.A. et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 2009 Jun 1; 25(11) 1422-3 https://doi.org/10.1093/bioinformatics/btp163 pmid:19304878</li>",
        "<li>Kent, C., Smith, A. D., Tyson, J., Stepniak, D., Kinganda-Lusamaki, E., Lee, T., Weaver, M., Sparks, N., Landsdowne, L., Wilkinson, S. A., Brier, T., Colquhoun, R., O’Toole, A. N., Kingebeni, P. M., Goodfellow, I. G., Rambaut, A., Loman, N. J., & Quick, J. (2024). PrimalScheme: open-source community resources for low-cost viral genome sequencing. Cold Spring Harbor Laboratory. https://doi.org/10.1101/2024.12.20.629611</li>",
        "<li>Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. arXiv preprint arXiv:1207.3907 [q-bio.GN] 2012</li>",
        "<li>Shen, W., Le, S., Li, Y., & Hu, F. (2016). SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation. PLOS ONE, 11(10), e0163962. https://doi.org/10.1371/journal.pone.0163962</li>",
        "<li>Constantinides B, Lees J, Crook DW. Deacon: fast sequence filtering and contaminant depletion. bioRxiv 2025.06.09.658732. https://doi.org/10.1101/2025.06.09.658732</li>",
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>",
    ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    }
    else {
        meta["doi_text"] = ""
    }
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine = new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

//
// Pipeline version qualified with the exact commit, e.g. 0.12.0-g44f4001, with -dirty appended when tracked files
// have uncommitted changes. workflow.commitId is only set for `nextflow run artic-network/amplicon-nf`, so for runs
// from a local clone the commit is read from projectDir/.git with JGit (bundled with Nextflow, no git binary needed).
//
def getPipelineVersion() {
    def version = workflow.manifest.version
    if (workflow.commitId) {
        return "${version}-g${workflow.commitId.take(7)}"
    }
    // Only projectDir/.git itself, never an enclosing repository (e.g. a copy of the pipeline inside another repo)
    if (workflow.projectDir.resolve('.git').exists()) {
        try {
            def git = org.eclipse.jgit.api.Git.open(workflow.projectDir.toFile())
            def head = git.getRepository().resolve('HEAD')
            def dirty = head != null && git.status().call().hasUncommittedChanges()
            git.close()
            if (head != null) {
                return "${version}-g${head.name().take(7)}${dirty ? '-dirty' : ''}"
            }
        }
        catch (Exception e) {
            log.warn("Could not read the git commit of ${workflow.projectDir}: ${e.message}")
        }
    }
    log.warn("Could not determine the amplicon-nf git commit, the pipeline version is recorded as ${version}-commit-unknown")
    return "${version}-commit-unknown"
}

//
// The pipeline parameters which differ from their defaults, for the (public) Pathoplexus `comment` field, e.g.
// "amplicon-nf non-default parameters: --min_coverage_depth 30 --normalise_depth 500"
// Only the analysis settings groups are included (no input / output paths, emails, hooks or Nextflow options) and
// absolute paths are reduced to their file name.
// NB: groups are matched on their nextflow_schema.json titles, update analysis_groups if a group is renamed.
//
def nonDefaultParamsText(summary_params) {
    def analysis_groups = ['Pipeline Settings', 'Nanopore (ONT) Pipeline Settings', 'Illumina Pipeline Settings']

    // Parameters with a default in the schema: a false / unset value only counts as non-default for these
    def schema = new groovy.json.JsonSlurper().parse(workflow.projectDir.resolve('nextflow_schema.json').toFile())
    def has_default = schema['$defs'].values().collectMany { group ->
        (group.properties ?: [:]).findAll { _name, property -> property.containsKey('default') }.keySet()
    }.toSet()

    def args = analysis_groups.collectMany { group ->
        (summary_params[group] ?: [:])
            .findAll { name, value -> value != null && !(value == false && !(name in has_default)) }
            .collect { name, value ->
                def text = value.toString()
                "--${name} ${text.startsWith('/') ? text.tokenize('/').last() : text}"
            }
    }
    return "amplicon-nf non-default parameters: " + (args ? args.join(' ') : 'none (all defaults)')
}

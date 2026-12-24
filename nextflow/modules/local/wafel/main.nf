process WAFEL {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // wafel is not on bioconda/biocontainers yet. Build the image from containers/Dockerfile in the
    // wafel repository (python and every dependency pinned there) and set the two names below.
    container "${(workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer') && !task.ext.singularity_pull_docker_container
        ? 'oras://docker.io/REPLACE_ME/wafel-sif:0.3.0rc1'
        : 'docker.io/REPLACE_ME/wafel:0.3.0rc1'}"

    input:
    // Same tuple as WAKHAN: normal_input/normal_index are [] for tumour-only samples, breakpoints is [] when no SV calls exist
    tuple val(meta), path(tumor_input), path(tumor_index), path(normal_input), path(normal_index), path(vcf), path(breakpoints)
    tuple val(meta2), path(reference)
    // Staged next to the FASTA so that parallel workers do not race to build the .fai
    tuple val(meta3), path(fai)

    output:
    tuple val(meta), path("*.segments.tsv")       , emit: segments
    tuple val(meta), path("*.solutions.tsv")      , emit: solutions
    tuple val(meta), path("*.alternatives.tsv")   , emit: alternatives
    tuple val(meta), path("*.phaselets.tsv.gz")   , emit: phaselets
    // Named explicitly: the glob *.bins.tsv.gz would also match the normal's table
    tuple val(meta), path("${prefix}.bins.tsv.gz")        , emit: bins
    tuple val(meta), path("${prefix}.normal.bins.tsv.gz") , emit: normal_bins, optional: true
    tuple val(meta), path("*.hap.tsv.gz")         , emit: hap
    tuple val(meta), path("*.run.json")           , emit: run_json
    tuple val(meta), path("*.png")                , emit: plots, optional: true
    tuple val("${task.process}"), val('wafel'), eval("wafel --version 2>/dev/null | sed 's/^wafel //'"), topic: versions, emit: versions_wafel

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    prefix       = task.ext.prefix ?: "${meta.id}"
    def phased   = vcf ? "--vcf ${vcf}" : ''
    def normal   = normal_input ? "--normal-bam ${normal_input}" : ''
    def bkps     = breakpoints  ? "--breakpoints ${breakpoints}" : ''
    // LRSomatic samplesheets carry sex as female/male; anything else lets wafel infer it
    def sex      = meta.sex == 'female' ? '--sex XX' : meta.sex == 'male' ? '--sex XY' : ''
    def link_fai = fai.name != reference.name + ".fai" ? "ln -sf ${fai} ${reference.name}.fai\n" : ''

    """
    ${link_fai}wafel \\
        run \\
        --tumour-bam ${tumor_input} \\
        ${normal} \\
        ${phased} \\
        ${bkps} \\
        --reference ${reference} \\
        --prefix ${prefix} \\
        --outdir . \\
        ${sex} \\
        ${args} \\
        --threads ${task.cpus}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.segments.tsv ${prefix}.solutions.tsv ${prefix}.alternatives.tsv ${prefix}.run.json
    echo | gzip > ${prefix}.phaselets.tsv.gz
    echo | gzip > ${prefix}.bins.tsv.gz
    echo | gzip > ${prefix}.hap.tsv.gz
    touch ${prefix}.profile.png ${prefix}.sunrise.png ${prefix}.lattice.png
    """
}

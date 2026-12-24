#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// Stages 2 and 3 of the real-data validation, matched data:
// mix tumour and normal reads -> count -> put the subclonal chromosomes in place -> fit every variant -> score.

process MIX {
    tag "${key}"
    label 'samtools'

    input:
    tuple val(key), val(s_t), val(s_n), val(chroms), path(t_bam), path(t_bai), path(n_bam), path(n_bai)

    output:
    tuple val(key), val(chroms), path('m.bam'), path('m.bam.bai')

    script:
    """
    mkfifo t.pipe n.pipe
    samtools view -@2 -u --subsample-seed ${params.seed} --subsample ${s_t} -o t.pipe ${t_bam} ${chroms} & a=\$!
    samtools view -@2 -u --subsample-seed ${params.seed} --subsample ${s_n} -o n.pipe ${n_bam} ${chroms} & b=\$!
    samtools merge -f -@3 --output-fmt BAM,level=1 --write-index -o m.bam##idx##m.bam.bai t.pipe n.pipe
    wait \$a
    wait \$b
    rm t.pipe n.pipe
    """
}

// Normal reads whose hash is above CUT. No mixture with s_normal <= CUT contains any of them.
process NORMAL {
    tag "${key}"
    label 'samtools'

    input:
    tuple val(key), val(cut), path(n_bam), path(n_bai)

    output:
    tuple val(key), val(''), path('n.bam'), path('n.bam.bai')

    script:
    """
    samtools view -@${task.cpus} -b --output-fmt-option level=1 --subsample-seed ${params.seed} --subsample ${cut} -U n.bam -o /dev/null ${n_bam}
    samtools index -@${task.cpus} n.bam
    samtools quickcheck n.bam
    """
}

process COUNT {
    tag "${key}"
    label 'wafel'

    input:
    tuple val(key), val(chroms), path(bam), path(bai), path(vcf), path(tbi)
    tuple path(fasta), path(fai)

    output:
    tuple val(key), path("${key}.bins.tsv.gz"), path("${key}.hap.tsv.gz"), path("${key}.count_qc.json")

    script:
    def contigs = chroms ? "--contigs ${chroms}" : ''
    """
    wafel count --bam ${bam} --vcf ${vcf} --reference ${fasta} --threads ${task.cpus} --tag-mode ${params.tag_mode} ${contigs} --prefix ${key} --outdir .
    """
}

// Reads outside X are the same for every f, so only X is mixed again and replaces its rows.
process SPLICE {
    tag "${id}"
    label 'wafel'
    label 'small'

    input:
    tuple val(id), val(chroms), path(base), path(x)

    output:
    tuple val(id), path("${id}.bins.tsv.gz"), path("${id}.hap.tsv.gz"), path("${id}.count_qc.json")

    script:
    """
    splice.py ${base[0].name.replace('.bins.tsv.gz', '')} ${x[0].name.replace('.bins.tsv.gz', '')} ${id} ${chroms}
    """
}

process FIT {
    tag "${id}_${variant}"
    label 'wafel'
    label 'small'
    publishDir "${params.outdir}/fits", mode: 'copy'

    input:
    tuple val(id), path(tumour), path(normal), path(sv), val(variant), path(config), val(use_sv), val(fixed)

    output:
    path "${id}_${variant}"

    script:
    def t = tumour[0].name.replace('.bins.tsv.gz', '')
    def n = normal[0].name.replace('.bins.tsv.gz', '')
    def b = use_sv ? "--breakpoints ${sv}" : ''
    """
    wafel fit --bins ${t}.bins.tsv.gz --hap ${t}.hap.tsv.gz --qc ${t}.count_qc.json \\
        --normal-bins ${n}.bins.tsv.gz --normal-qc ${n}.count_qc.json \\
        ${b} ${fixed} --genome ${params.genome} --config ${config} --no-plots \\
        --prefix ${id}_${variant} --outdir ${id}_${variant}
    """
}

process SCORE {
    label 'wafel'
    label 'small'
    publishDir params.outdir, mode: 'copy'

    input:
    path fits, stageAs: 'fits/*'
    path mixtures
    path truth
    path wbench

    output:
    path '*.tsv'

    script:
    """
    score.py --fits fits --mixtures ${mixtures} --truth ${truth} --wbench ${wbench}
    """
}

def with_index(bam) {
    def b = file(bam, checkIfExists: true)
    [b, file("${bam}.bai", checkIfExists: true)]
}

workflow {
    lines = Channel.fromPath(params.samples, checkIfExists: true).splitCsv(header: true)
        .map { r -> [r.line, with_index(r.tumour_bam), with_index(r.normal_bam), file(r.phased_vcf, checkIfExists: true),
                     file("${r.phased_vcf}.tbi", checkIfExists: true), file(r.breakpoints, checkIfExists: true)] }

    mixtures = Channel.fromPath(params.mixtures, checkIfExists: true).splitCsv(header: true)
        .filter { r -> !params.only || r.id ==~ params.only }
        .map { r -> [r.line, r, "${r.line}_c${r.purity}_D${r.depth}_base".toString(), "${r.line}_normal_${r.normal_cut}".toString()] }

    // one mixture without subclones per line, purity and depth; one mixture of X per subclonal row
    base = mixtures.map { l, r, b, n -> [l, b, r.s_tumour, r.s_normal, ''] }.unique()
    subclonal = mixtures.filter { l, r, b, n -> r.x_chroms }
        .map { l, r, b, n ->
            def (c, f, t, s) = [r.purity, r.f, r.s_tumour, r.s_normal]*.toBigDecimal()
            def x = s * (1 - c * f)
            [l, r.id, (t * f).setScale(6, java.math.RoundingMode.HALF_EVEN).toPlainString(),
             x.divide(1 - c, 6, java.math.RoundingMode.HALF_EVEN).toPlainString(), r.x_chroms] }

    MIX(base.mix(subclonal).combine(lines, by: 0).map { l, k, st, sn, x, t, n, v, i, s -> [k, st, sn, x] + t + n })
    NORMAL(mixtures.map { l, r, b, n -> [l, n, r.normal_cut] }.unique().combine(lines, by: 0).map { l, k, cut, t, n, v, i, s -> [k, cut] + n })

    vcfs = lines.map { l, t, n, v, i, s -> [l, v, i] }
    COUNT(MIX.out.mix(NORMAL.out).map { k, x, b, i -> [k.tokenize('_')[0], k, x, b, i] }.combine(vcfs, by: 0).map { it.drop(1) },
          Channel.value([file(params.reference, checkIfExists: true), file("${params.reference}.fai", checkIfExists: true)]))
    counts = COUNT.out.map { k, b, h, q -> [k, [b, h, q]] }

    SPLICE(mixtures.filter { l, r, b, n -> r.x_chroms }.map { l, r, b, n -> [b, r.id, r.x_chroms] }.combine(counts, by: 0)
        .map { b, id, x, c -> [id, x, c] }.combine(counts, by: 0).map { id, x, c, d -> [id, x, c, d] })

    tumour = mixtures.filter { l, r, b, n -> !r.x_chroms }.map { l, r, b, n -> [b, r.id] }.combine(counts, by: 0).map { b, id, c -> [id, c] }
        .mix(SPLICE.out.map { id, b, h, q -> [id, [b, h, q]] })
    normal = mixtures.map { l, r, b, n -> [n, r.id, l, r] }.combine(counts, by: 0).map { n, id, l, r, c -> [l, id, c, r] }
        .combine(lines, by: 0).map { l, id, c, r, t, nb, v, i, s -> [id, c, s, r] }

    variants = Channel.fromPath(params.variants, checkIfExists: true).splitCsv(header: true)
        .map { v -> [v.variant, file("${params.configs}/${v.config}", checkIfExists: true), v.breakpoints == 'yes', v.fixed == 'yes'] }

    FIT(tumour.join(normal).combine(variants)
        .map { id, t, n, s, r, v, cfg, sv, fix -> [id, t, n, s, v, cfg, sv, fix ? "--purity ${r.purity} --ploidy ${r.ploidy_true}" : ''] })

    if (params.truth) {
        SCORE(FIT.out.collect(), file(params.mixtures), file(params.truth, checkIfExists: true), file("${projectDir}/../../../benchmarks/wbench", checkIfExists: true))
    }
}

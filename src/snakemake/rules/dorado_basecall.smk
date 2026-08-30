rule dorado_basecall_extra:
    """
    Created:
        2026-08-27
    Aim:
        Basecall Nanopore reads with dorado, writing BAM to stdout.
        filler is a key of mwconf['ids'] pointing to a pod5 directory
        (see tables/*ids.tsv). extra encodes CLI options through the
        tables/extra mechanism (params_extra), e.g. model, --reference,
        --modified-bases, --kit-name, --device.
    Note:
        No conda package exists for dorado (checked conda-forge, bioconda,
        nanoporetech channels) so this rule uses the dorado binary from the
        host PATH. Install it independently (GitHub releases / apt).
        The GPU concurrency resource is named 'cuda' (not gpu / gpus /
        nvidia_gpu) because the slurm and slurm-jobstep executors map those
        names to the sbatch/srun --gpus flag, which fails on clusters without
        a GPU GRES configured.
    Test:
        out/dorado/basecaller_exko/20260824_0939_2B_PBO69361_3e36c743.bam
    """
    input:
        pod5 = lambda wildcards: eval(mwconf['ids'][wildcards.filler])
    output:
        bam = "out/{tool}{extra}/{filler}.bam"
    log:
        "out/{tool}{extra}/{filler}.log"
    benchmark:
        "out/{tool}{extra}/{filler}.benchmark.tsv"
    threads:
        MAX_THREADS
    resources:
        cuda = 4,
        mem_mb = 16000
    params:
        extra = params_extra
    wildcard_constraints:
        tool = "dorado/basecaller"
    shell:
        """
        mkdir -p out/{wildcards.tool}{wildcards.extra}
        dorado basecaller {params.extra} {input.pod5} > {output.bam} 2> {log}
        """

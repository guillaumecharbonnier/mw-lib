rule clair3_call_extra:
    """
    Created:
        2026-08-30
    Doc:
        https://github.com/HKU-BAL/Clair3
    Note:
        Clair3 v2 is a deep-learning small-variant caller for long reads
        (PyTorch, CPU is fine). The model directory is resolved from the ids
        table via the {model_id} wildcard; the value is a shell expression
        pointing into the clair3 conda env, which ships all models under
        $CONDA_PREFIX/bin/models/ (e.g. ont/r1041_e82_400bps_sup_v520 for ONT
        R10.4.1 sup@v5.2.0 basecalls). Tool-specific CLI options (e.g.
        --platform=ont) go through extraids.
        run_clair3.sh writes vcf.gz inside its --output dir; the rule runs it
        with --output = the parent dir of the declared output (which is
        merge_output.vcf.gz, as in the reference mw-nanopore project).
    Test:
        out/clair3/call_exko_fa-genome-mm39/clair3-model-r1041-sup-v520/bam/S18_TAL1_LMO1/merge_output.vcf.gz
    """
    input:
        bam="out/{filler}.bam",
        bai="out/{filler}.bam.bai",
        fa=lambda wildcards: eval(mwconf['ids'][wildcards.fa_genome_id])
    output:
        vcf="out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}/merge_output.vcf.gz"
    log:
        "out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}.log"
    benchmark:
        "out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}.benchmark.tsv"
    params:
        model=lambda wildcards: eval(mwconf['ids'][wildcards.model_id])[0],
        extra=params_extra
    conda:
        "../envs/clair3.yaml"
    wildcard_constraints:
        tool="clair3/call"
    threads: 8
    resources:
        mem_mb=16000
    shell:
        """
        mkdir -p `dirname {output.vcf}`
        run_clair3.sh --bam_fn={input.bam} --ref_fn={input.fa} --model_path={params.model} --threads={threads} --sample_name=`basename {input.bam} .bam` --output=`dirname {output.vcf}` --include_all_ctgs {params.extra} 2>&1 | tee {log}
        """

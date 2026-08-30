rule clair3_call_extra:
    """
    Created:
        2026-08-30
    Doc:
        https://github.com/HKU-BAL/Clair3
    Note:
        Clair3 v2 is a deep-learning small-variant caller for long reads
        (PyTorch, CPU is fine). The model directory (pileup.pt +
        full_alignment.pt) is resolved from the ids table via the {model_id}
        wildcard; the project provides it (e.g. downloaded with the generic
        wget rule and assembled into a directory). Tool-specific CLI options
        (e.g. --platform=ont, --enable_dwell_time) go through extraids.
        run_clair3.py writes vcf.gz inside its --output dir; this rule moves
        it to the snakemake output path.
    Test:
        out/clair3/call_exko_fa-genome-mm39/clair3-model-r1041-sup-v520-with-mv/bam/S18_TAL1_LMO1.vcf.gz
    """
    input:
        bam="out/{filler}.bam",
        bai="out/{filler}.bam.bai",
        fa=lambda wildcards: eval(mwconf['ids'][wildcards.fa_genome_id]),
        model=lambda wildcards: eval(mwconf['ids'][wildcards.model_id])
    output:
        vcf="out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}.vcf.gz"
    log:
        "out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}.log"
    benchmark:
        "out/{tool}{extra}_{fa_genome_id}/{model_id}/{filler}.benchmark.tsv"
    params:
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
        CLAIR3_TMP=`mktemp -d`
        run_clair3.sh --bam_fn={input.bam} --ref_fn={input.fa} --model_path={input.model} --threads={threads} --sample_name=`basename {input.bam} .bam` --output=$CLAIR3_TMP {params.extra} 2>&1 | tee {log}
        mv $CLAIR3_TMP/vcf.gz {output.vcf}
        rm -rf $CLAIR3_TMP
        """

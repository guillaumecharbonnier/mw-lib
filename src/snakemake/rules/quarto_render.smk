rule quarto_render:
    """
    Created:
        2026-11-27
    Aim:
        Render ONE quarto document (.qmd) to html, document-scoped: projects
        consume single pages (out/quarto/render/x.html), not whole sites.
        Replaces the "render src/qmd/x.qmd first" human steps several
        dev_ont_* rules still carry.
    Note:
        One quarto project per repo is the assumption (true for mw-nanopore
        and mw-nanopore-vs-moabi): the document's directory defaults to
        src/qmd, overridable per document through the optional global
        QUARTO_DOC_DIRS = {"name": "some/dir"} in a project's
        variables.snake. The shell cds into that project directory (its
        _quarto.yml provides shared config), renders the document and writes
        with --output-dir into the workflow-level out/quarto/render/ —
        verified to work for single-document renders in quarto 1.8.27. A
        document that belongs to no project renders fine too (quarto falls
        back to defaults). Support files (x_files/) land next to the html
        inside out/quarto/render/.
        One quarto output area per workflow: several documents sharing a
        basename would fight over out/quarto/render/{name}.html, so document
        names are unique across the repo (they are by convention).
        The conda quarto.yaml pins the same version the standalone install
        uses here (1.8.27): quarto re-flows and re-ids html between releases,
        and downstream comparisons diff that html.
    Test:
        out/quarto/render/sv_comparison.html
        (rule sv_all in mw-nanopore-vs-moabi drives this)
    """
    input:
        doc = lambda w: os.path.join(
            globals().get("QUARTO_DOC_DIRS", {}).get(w.name, "src/qmd"),
            w.name + ".qmd"),
    output:
        "out/quarto/render/{name}.html",
    wildcard_constraints:
        name = "[^/]+",
    params:
        project = lambda w, input: os.path.dirname(input.doc),
        outdir = lambda w, output: os.path.abspath("out/quarto/render"),
    conda:
        "../envs/quarto.yaml"
    # one quarto process per Quarto project at a time: single-document
    # renders of the same project share .quarto/ and _freeze/, and two
    # concurrent quarto CLIs there race (observed 2026-12-01: one render of
    # the pair dies with exit 1 while the sibling succeeds). A named global
    # resource of 1 is the Snakemake 9 way to serialize (concurrency-group
    # was removed); undeclared resources default to unlimited, so projects
    # that never hit the cap are unaffected.
    resources:
        quarto = 1,
    shell:
        """
        cd {params.project} && quarto render {wildcards.name}.qmd --to html --output-dir {params.outdir}
        """

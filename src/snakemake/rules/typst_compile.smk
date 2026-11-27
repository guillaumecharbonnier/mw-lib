rule typst_compile:
    """
    Created:
        2026-11-27
    Aim:
        Compile a Typst source into a PDF, for every mw-* project that
        documents things in Typst (kodeck SPEC §10 books, reports...).
        The input is the source path in the project tree, NOT an out/ copy:
        a .typ is a project entry — its relative #import "theme/base.typ",
        its fonts and its vendored packages must stay reachable, so --root
        is the project root and the tree is not mirrored into out/.
        This is a deliberate deviation from the usual out/{filler} pattern,
        and the reason the wrapper stays dumb about naming: content-stamping
        or delivery names (e.g. _forma) belong to the project's own rule.
    Note:
        Compile options travel in the output path, typst-style:
        out/typst/compile/theme-minimal/src/deck/deck.pdf
        -> typst compile --input theme=minimal
        (the opts wildcard is one "key-value" token, split on the first dash;
        use opts "none" when no --input is needed).
        Project-specific CLI knobs live in the optional global dict
        TYPST_KNOBS, set by the project's variables.snake and keyed by the
        first path component of the source (plus a "default" key), so this
        rule stays project-blind. Example (mw-nanopore-vs-moabi):
            TYPST_KNOBS = {
                "src": "--font-path src/deck/fonts --package-path src/deck/vendor/packages --ignore-system-fonts",
                "default": "",
            }
        Pin the typst version in the env (../envs/typst.yaml): page layout
        moves between typst releases, so an unpinned wrapper silently
        re-flows a fitted document.
    Test:
        out/typst/compile/theme-minimal/src/deck/deck.pdf
        (rule sv_deck_publish in mw-nanopore-vs-moabi consumes this)
    """
    input:
        "{filler}.typ"
    output:
        "out/typst/compile/{opts}/{filler}.pdf"
    params:
        inputs = lambda w: "" if w.opts == "none" else "--input " + w.opts.replace("-", "=", 1),
        knobs = lambda w: (globals().get("TYPST_KNOBS", {})
                           .get(w.filler.split("/")[0],
                                globals().get("TYPST_KNOBS", {}).get("default", ""))),
        root = ".",
    wildcard_constraints:
        opts = "[a-zA-Z0-9_.-]+",
    conda:
        "../envs/typst.yaml"
    shell:
        """
        typst compile --root {params.root} {params.knobs} {params.inputs} {input} {output}
        """

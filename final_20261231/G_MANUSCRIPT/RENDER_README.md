# Concise paper rendering, 31 December 2026

This is a research draft, not a submission or original Gate D PASS. The vector schematic is analytical only; no fake measured curves. Generate the figure with Python + matplotlib:

    python figures/make_concept.py

The article's canonical source is CONCISE_MAIN_EN.md; the expanded MANUSCRIPT_DRAFT_EN.md and SUPPLEMENT_PROOF_MAP.md remain available. The checked local PDF used pandoc to DOCX (native equation conversion) and headless LibreOffice PDF export, because the cloud TeX format was unavailable. Rendering checked all six A4 pages and the conceptual figure. The PDF is a private delivered derivative; repo retains reproducible text/vector source.

To reproduce in this directory:

    python - <<'PY'
    from pathlib import Path
    s=Path('CONCISE_MAIN_EN.md').read_text().replace('figures/concept.svg','figures/concept.png')
    lines=s.splitlines(); title=lines[0].lstrip('# ')
    p='---\ntitle: "'+title+'"\ndate: "31 December 2026"\n---\n\n'+'\n'.join(lines[2:])+'\n'
    Path('paper_docx.md').write_text(p)
    PY
    pandoc paper_docx.md -s -o paper.docx
    python format_docx.py
    soffice --headless --convert-to pdf --outdir . TIRG_RESEARCH_DRAFT_20261231.docx

The figure source is matplotlib, the main PDF local render SHA-256 at the time of final inspection was eadcac3a75817300fb672b42c584b7118c5c47c5dc60662707e5d3f6d1f16149, not a hash of any later Library normalization or a cross-version byte-reproduction promise. Font and PDF metadata can vary. The conceptual figure labels are proof statements, not an empirical or simulation estimate.

The actual latest original deep Schur proof is R160: both candidates' deterministic low-state inputs have true sign after high feedback paid; full state-adaptive low response remains unclosed. Original D status continues to be open.

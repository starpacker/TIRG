# Concise paper rendering, 31 December 2026

This is a research draft, not a submission or original Gate D PASS. The vector schematic is analytical only; no fake measured curves. Generate the figure with Python + matplotlib:

    python figures/make_concept.py

The article's canonical source is CONCISE_MAIN_EN.md; the expanded MANUSCRIPT_DRAFT_EN.md and SUPPLEMENT_PROOF_MAP.md remain available. The updated R165 manuscript includes the exact handedness calibration result and the latest collective-feedback boundary. The checked local PDF used pandoc to DOCX (native equation conversion) and headless LibreOffice PDF export, because the cloud TeX format was unavailable. Rendering checked all six A4 pages and the conceptual figure. The PDF is a private delivered derivative; repo retains reproducible text/vector source.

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

The figure source is matplotlib, the updated R165 main PDF local render SHA-256 at final inspection was 8b401be21222431ddb97c9ac27e3eecd94095f0128f87ef893180970c5b8e4b7, not a hash of any later Library normalization or a cross-version byte-reproduction promise. Font and PDF metadata can vary. The conceptual figure labels are proof statements, not an empirical or simulation estimate.

R160–R164 and the separately reviewed independent collaboration show deterministic and single-adaptive-mode stability and a true joint posterior field/gradient thermal matrix necessity. The full multimode adaptive low feedback remains unclosed. Original D status continues to be open. All six pages of the updated manuscript were rendered and inspected, including the corrected native equations on page four; the source-to-PDF reproducibility recipe and formatting script are updated.

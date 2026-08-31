# Manuscript material owned by this analysis

The manuscript is a collaboration. This analysis owns one Results section, its
Methods subsections, a Supplementary Methods block, and a set of supplementary
figures and tables.

| File | Contents |
|---|---|
| `methods.md`, `supplementary_methods.md` | superseded earlier draft, kept only until the age-decoding section is restored to `manuscript_text.html` |
| `numbers/<date>/` | output of `scripts/90_manuscript_numbers.R`, one directory per run |
| `manuscript_text.html` | the Results, Figure 4 caption, Methods and Supplementary Methods, as source |
| `html2docx.py` | renders that source to `.docx` |

## Building the Word file

```
python3 manuscript/html2docx.py manuscript/manuscript_text.html <out>.docx
```

Equations are written as LaTeX inside `<pre>` blocks, and inline math as
`<code>`. Both are converted to native Word equations through pandoc, so
pandoc must be on `PATH` (or installed as `pypandoc_binary`). Without it the
script still runs and leaves the LaTeX as monospace text.

## Numbering

Supplementary figures are **SX1 … SX36** and supplementary tables **SY1 … SY9**,
independent of the collaborators' numbering, which shifts between drafts; items
are renumbered only at assembly. `R/supplementary.R` holds the figure registry
and is the single place a number maps to a file, so a change there has to be
matched in `supplementary_captions.html`.

Municipality-level results ship as data files rather than numbered tables.

## Where numbers come from

Every quantity quoted in the draft comes from `scripts/90_manuscript_numbers.R`,
never from a one-off console command. Run it, then cite the date-stamped
directory the draft was built against.

Text below that reads `[FROM 90]` marks a number that must be filled from the
current extract rather than typed from memory.

# Manuscript material owned by this analysis

The manuscript is a collaboration. This analysis owns one Results section, its
Methods subsections, a Supplementary Methods block, and a set of supplementary
figures and tables.

| File | Contents |
|---|---|
| `methods.md` | the Methods subsections belonging to this analysis |
| `supplementary_methods.md` | the Supplementary Methods block |
| `figures_and_tables.md` | which script output becomes which numbered item |
| `results.md` | the Results section (not yet written) |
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

Supplementary figures are **SX1, SX2, …** and supplementary tables **STX1, STX2, …**.
The numbering is deliberately independent of the collaborators' — theirs shifts
between drafts, so items are renumbered only at assembly.

## Where numbers come from

Every quantity quoted in the draft comes from `scripts/90_manuscript_numbers.R`,
never from a one-off console command. Run it, then cite the date-stamped
directory the draft was built against.

Text below that reads `[FROM 90]` marks a number that must be filled from the
current extract rather than typed from memory.

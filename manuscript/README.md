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

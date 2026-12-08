# CLAUDE.md — modelling-intro

Project conventions for the `modelling-intro` R tutorial repository.

---

## R Style Guide

1. Use `=` for assignment (never `<-`).
2. Use `=` inside function calls (never `<-`).
3. One space around binary operators (`+`, `-`, `*`, `/`, `=`, `==`, `<`, `>`, `&`, `|`).
4. One space after commas; no space before.
5. No space between function name and opening parenthesis.
6. Continuation lines align with the opening parenthesis of the call above.
7. No trailing whitespace at end of lines.
8. Flag and fix all spelling typos in comments, strings, and prose. Flag typos in the Claude session before fixing them in the script.
9. Use `message()` instead of `cat()` for metadata/status output — suppressible with `message = FALSE` in knitr chunks.
10. `message = FALSE` and `warning = FALSE` are independent knitr chunk options. The libs chunk (source calls) must have `message = FALSE` in its own chunk header; `opts_chunk$set()` only applies to subsequent chunks.
11. No trailing comments re-stating what the code does. Comments only for non-obvious WHY.

---

## Repository Layout

```
Rmd/            Tutorial R Markdown files (IBM_*, CEA_*, PSA_*)
lib/            Shared R functions (ibm_functions.R)
standalone/     Self-contained course scripts (download lib via curl)
docs/           Generated HTML output (git-tracked for GitHub Pages)
knit_markdown_files.R   Batch renderer (parallel via mclapply)
check_setup.R           Pre-course package checker
.claude/skills/         Local skills (not committed to git)
```

---

## IBM Function Library (`lib/ibm_functions.R`)

### Parameter naming

Prefer descriptive "target" names over raw counts:

| Old (avoid)        | Current (preferred)     | Derived inside         |
|--------------------|-------------------------|------------------------|
| `num_schools`      | `target_class_size`     | `set_schools()`        |
| `num_workplaces`   | `target_workplace_size` | `set_workplaces()`     |
| `max_velocity`     | `max_step_size`         | —                      |

Derivation logic lives *inside* the setter function only — never duplicated in the caller.

### Defaults

- `target_class_size = 10`
- `target_workplace_size = 10`
- `max_step_size = 1` (random walk)
- `vaccine_coverage = 0` — only set non-zero in vaccination scenarios

### Individual path tracking (`geo_plot_health_states`)

The tracked individual is selected as the one closest to the centre of the area:
```r
participant_id <<- which.min(diff_cntr)
```
(`which(order(diff_cntr) == 1)` is wrong — it returns the rank of individual #1, not the most central.)

### Legend placement

Legends are placed **outside** the plot box using:
```r
legend_inset_y = -(par("mai")[3] / par("pin")[2]) * 0.5
legend('topleft', ..., xpd = NA, inset = c(0, legend_inset_y), bty = 'n')
```
The dynamic inset scales correctly for both full-figure animation and smaller layout panels.
Top margin is set to `par(mar = c(5.1, 4.1, 5.5, 2.1))` before spatial and proportions plots.
Default margins are restored before boxplots: `par(mar = c(5.1, 4.1, 4.1, 2.1))`.

---

## R Markdown Tutorials

### Reproducible stochastic output

Visible chunk to students (no seed — they can re-run):
```r
```{r eval = FALSE}
run_ibm_random_walk()
```
```
Hidden chunk that produces stable HTML output:
```r
```{r echo = FALSE}
run_ibm_random_walk(rng_seed = 2026)
```
```

### show_results flag

- `show_results = FALSE` → student-facing HTML
- `show_results = TRUE` → `*_results.html` with visible solutions

### Chunk options

| Option           | Effect                                   |
|------------------|------------------------------------------|
| `message = FALSE`| Suppress `message()` calls               |
| `warning = FALSE`| Suppress warnings                        |
| `echo = FALSE`   | Hide code, show output                   |
| `eval = FALSE`   | Show code, don't run it                  |
| `include = FALSE`| Run silently (no code, no output shown)  |

---

## Batch Knitting (`knit_markdown_files.R`)

- Uses `mclapply()` for parallel rendering (macOS/Linux).
- `require('rmarkdown')` must be inside the worker function body so each forked process loads it independently.
- One core left free: `num_cores = max(1, detectCores() - 1)`.

---

## Standalone Course Scripts (`standalone/`)

Naming: `<Institution>_<Programme>_IBM_class.R`

These scripts:
1. Install and load `curl`.
2. Download `ibm_functions.R` from the GitHub raw URL.
3. Source `ibm_functions.R`.
4. Demonstrate IBM scenarios with inline comments.

Always use the same parameter names as `lib/ibm_functions.R` — keep in sync when renaming.
Call functions with brackets: `create_population_matrix()`, not `create_population_matrix`.

---

## Parameter Rename Checklist

- [ ] `lib/ibm_functions.R` — signature, default, body, printed output, `all_param` string
- [ ] `Rmd/IBM_*.Rmd` — evaluated and `eval = FALSE` chunks, prose
- [ ] `Rmd/IBM_*_results.Rmd` — scenario chunks, section titles
- [ ] `standalone/*.R` — mirror the new name
- [ ] Comments and prose mentioning the old name

---

## Commit Conventions

End every commit message with:
```
Co-Authored-By: Claude Sonnet 4.6 <noreply@anthropic.com>
```
Group logically related changes into one commit (e.g. one rename = one commit).

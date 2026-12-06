# chronodist

Guidance for agents and contributors working on chronodist.
chronodist is an R package that extends epidist with a chronofix-style model for line lists with wrong and missing dates.
The documentation rules below follow the [EpiAware package standards](https://epiawarepackagetools.epiaware.org/stable/reference/standards), adapted from Julia to R.
Where this file and those standards disagree, this file wins for chronodist.

## Related packages

- [epidist](https://epidist.epinowcast.org): the model types, families and `brms` machinery chronodist extends.
- [primarycensored](https://primarycensored.epinowcast.org): the double censored delay distributions in the likelihood.
- [EpiNow2](https://epiforecasts.io/EpiNow2/): delay convolution code worth reusing.
- [cfrnow](https://github.com/epiforecasts/cfrnow): marginalising an unknown outcome with a branch probability.
- [chronofix](https://epic-ic.github.io/chronofix/): the model chronodist follows.

## Principles

1. Keep the model simple and correct, and extend `brms` and epidist rather than building beside them.
2. Before writing new code, look for it in epidist, `brms` and primarycensored, then EpiNow2 and cfrnow.
   For example, threading comes from `brms`, delay pmfs from primarycensored, and post-processing and plots from epidist, tidybayes and ggdist.
3. The data set the observation model, as in epidist: every row has an observation time, the latest recorded date by default, and `obs_time = Inf` switches truncation off.
4. Follow epidist for the structure of the docs, its callouts and its API style, and link to its docs rather than restating them.
5. Show results with plots rather than tables, and let numbers make the case for speed or accuracy without claims.

## Documentation layout

The pkgdown site follows the four kinds of documentation, in this order.

| Group | Holds | Where |
|---|---|---|
| Home | The README | `README.Rmd` |
| Tutorials | Getting started, then worked examples | `vignettes/articles/` |
| How-to guides | Task pages and the FAQ | `vignettes/articles/` |
| Explanation | The model and its likelihood, and how it differs from chronofix | `vignettes/articles/` |
| Reference | Function reference, grouped by `@family` | `_pkgdown.yml` |

A group with no pages is left out.
Every exported function appears in the reference index.

## README

1. The "Why" section is a list of 3 to 6 bullets, each one sentence on why a user needs the package.
   It is not a feature list and not prose.
2. The headline example uses real executed output and shows a line list being corrected, not a bare call.
3. Scope caveats and internal detail stay out of the Why section and the first example.
4. A "Related packages" section has one bullet per sibling package, one sentence each, linked to its live docs.
5. The getting started vignette links to the README's Related packages section rather than repeating it.

## Prose

6. Write in UK English with short sentences, one sentence per line in Markdown and R Markdown, and no adjective padding.
   Do not use these words: comprehensive, cornerstone, current approaches, facilitate, foster, framework, harness, landscape, leverage, multifaceted, novel, nuanced, overarching, pivotal, practitioner, robust, streamline, synergy, utilise, utilize.
   `framework` and `harness` are fine when they name a specific thing.
7. A page opens with what it is for and who it is for, and points readers who need something else to the right page.
8. A tutorial or how-to lists what it assumes (packages, CmdStan, data) before its first step.
9. After each code block, one sentence says what the reader should take from it.
10. Asides get their own sentence, not dashes or brackets in the middle of an instruction.
11. A new term is italicised and defined in the sentence where it first appears.
12. Comments say why, not what.
    A comment records a decision or a constraint that the code does not show.
13. Comments, roxygen and docs say what is true now.
    They carry no issue or pull request numbers and no account of what the code used to do.
    `git blame` and the pull request hold that.
14. Release notes go in `NEWS.md` under the development version, one bullet per user-facing change, with the pull request linked.

## Code

15. Every exported function has roxygen documentation with `@param`, `@return`, `@family` where it fits, and an `@examples` section that runs.
    Wrap examples that need CmdStan or a model fit in `@examplesIf` rather than `\dontrun{}`.
16. Code passes `lintr::lint_package()` with the repository's `.lintr`.
    Keep lines under 80 characters.
17. Internal helpers start with `.cd_` and carry `@keywords internal`.
18. The Stan likelihood and its R reference (`.cd_upward()`) change together.
    Every change to one is covered by a test that they agree.

## Compute

Model fits and Stan compiles are heavy, and this package is often worked on by several agents on one machine.
Check load with `uptime` before a fit or benchmark, and wait if it exceeds the core count.
Use one chain on one core for checks.
Pages that fit models live in `vignettes/articles/`, so pkgdown runs them live and `R CMD check` does not.
Keep their fits small, and precompute one only if it is too slow to run in the pkgdown workflow.
Getting started is the exception: it is a CRAN vignette precompiled from `vignettes/chronodist.Rmd.orig` by the render-articles workflow.

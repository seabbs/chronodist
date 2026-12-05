
# Line List Date Correction and Delay Estimation with `epidist` <a href="https://samabbott.co.uk/chronodist/"><img src="man/figures/logo.png" align="right" height="139" alt="chronodist website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/seabbs/chronodist/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/seabbs/chronodist/branch/main/graph/badge.svg)](https://app.codecov.io/gh/seabbs/chronodist)

<!-- TODO: add the r-universe badge once chronodist is on an r-universe. -->

<!-- TODO: add the CRAN downloads badge once chronodist is on CRAN. -->

[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/seabbs/chronodist/blob/main/LICENSE)
[![GitHub
contributors](https://img.shields.io/github/contributors/seabbs/chronodist)](https://github.com/seabbs/chronodist/graphs/contributors)
<!-- TODO: add the Zenodo DOI badge once a release is archived. -->
<!-- badges: end -->

## Summary

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. Builds on the model of ‘chronofix’ by
Knock and Nash (2026) <https://github.com/epic-ic/chronofix>, which
corrects line list dates by sampling the true dates, following the
latent variable approach of Ward et al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153).
Here the true dates and error indicators are marginalised out, so the
model is fitted with ‘epidist’ and ‘brms’ and every delay, the error
probability and the missingness probability can take a ‘brms’ formula.
Real-time right truncation is accounted for across every delay, and the
censored delay distributions come from ‘primarycensored’, following Park
et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520).

## Quickstart

To learn more about `chronodist` we recommend reading the vignettes in
this order:

- To get started, [fitting a model to a line list with wrong and missing
  dates](https://samabbott.co.uk/chronodist/articles/chronodist.html).
- For the likelihood and how it relates to `chronofix`, the [model
  guide](https://samabbott.co.uk/chronodist/articles/model.html).
- For a worked example on real data, [the Ebola line list compared with
  `chronofix`](https://samabbott.co.uk/chronodist/articles/ebola.html).
- For estimates part way through an outbreak, [real-time delays during
  the Ebola
  epidemic](https://samabbott.co.uk/chronodist/articles/real-time.html).

## Installation

<details>

<summary>

Installing the package
</summary>

<!-- TODO: add the r-universe install once chronodist is on an r-universe. -->

Install the development version from GitHub with the [`pak`
package](https://pak.r-lib.org/).

``` r
pak::pak("seabbs/chronodist") # nolint: nonportable_path_linter.
```

This also installs `epidist`, `brms` and `primarycensored`.

You can install a specific commit or tag in the same way, for example to
try an unreleased feature.

``` r
pak::pak("seabbs/chronodist@main") # nolint: nonportable_path_linter.
```

Replace `main` with the commit or tag you need.

</details>

<details>

<summary>

Installing CmdStan (optional)
</summary>

`chronodist` fits its models with `brms` through `epidist`. The default
`rstan` backend needs no further setup. The faster `cmdstanr` backend
needs [CmdStan](https://mc-stan.org/users/interfaces/cmdstan) and a
working C++ toolchain. See the [*Getting started with
`cmdstanr`*](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
vignette for details. The brief version is:

``` r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

CmdStan only needs installing once per machine.

</details>

## Resources

<details>

<summary>

Organisation website
</summary>

The [epinowcast website](https://www.epinowcast.org/) links to related
packages, [blog posts](https://www.epinowcast.org/blog.html) and
[seminars](https://www.epinowcast.org/seminars.html).

</details>

<details>

<summary>

Community forum
</summary>

The [epinowcast community forum](https://community.epinowcast.org/) has
areas for [questions and
answers](https://community.epinowcast.org/c/interface/15) and [new
methods and tools](https://community.epinowcast.org/c/projects/11).

</details>

<details>

<summary>

Related packages
</summary>

- [`epidist`](https://epidist.epinowcast.org/) estimates delays from
  line lists without date errors. `chronodist` extends it.
- [`primarycensored`](https://primarycensored.epinowcast.org/) provides
  the censored delay distributions `chronodist` uses.
- [`cfrnow`](https://github.com/epiforecasts/cfrnow) estimates the case
  fatality risk in real time with `epidist`.
- [`epinowcast`](https://package.epinowcast.org/) and
  [`EpiNow2`](https://epiforecasts.io/EpiNow2/) nowcast incidence and
  estimate reproduction numbers from counts.
- [EpiAware](https://epiaware.org/) builds composable models in Julia,
  for when you need more flexibility than these packages give.

</details>

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/seabbs/chronodist/issues), or open a
[pull request](https://github.com/seabbs/chronodist/pulls). See the
epinowcast [contributing
guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md)
for more information.

### How to make a bug report or feature request

Please briefly describe your problem and the output you expect in an
[issue](https://github.com/seabbs/chronodist/issues). If you have a
question, please ask on the [forum](https://community.epinowcast.org/)
instead.

### Code of Conduct

Please note that `chronodist` is released with a [Contributor Code of
Conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## Citation

If you use `chronodist` in your work, please consider citing it using
`citation("chronodist")`.

<details>

<summary>

Package citation information
</summary>

``` r
citation("chronodist")
To cite package 'chronodist' in publications use:

  Abbott S (2026). _chronodist: Line List Date Correction and Delay
  Estimation with 'epidist'_. <https://github.com/seabbs/chronodist>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {chronodist: Line List Date Correction and Delay Estimation with 'epidist'},
    author = {Sam Abbott},
    year = {2026},
    url = {https://github.com/seabbs/chronodist},
  }
```

</details>

If using our methodology, or the methodology on which ours is based,
please cite the relevant work. This may include:

- [`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash,
  whose model `chronodist` follows.
- [Estimating epidemiological delay distributions for infectious
  diseases](https://doi.org/10.1101/2024.01.12.24301247) by Park *et
  al.* (2024).
- [Best practices for estimating and reporting epidemiological delay
  distributions of infectious
  diseases](https://doi.org/10.1371/journal.pcbi.1012520) by Charniga
  *et al.* (2024).
- The [`primarycensored`](https://primarycensored.epinowcast.org/) and
  [`epidist`](https://epidist.epinowcast.org/) packages, using
  `citation("primarycensored")` and `citation("epidist")`.

## Contributors

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->

<!-- prettier-ignore-start -->

<!-- markdownlint-disable -->

All contributions to this project are gratefully acknowledged using the
[`allcontributors` package](https://github.com/ropensci/allcontributors)
following the [allcontributors](https://allcontributors.org)
specification. Contributions of any kind are welcome!

<a href="https://github.com/seabbs/chronodist/commits?author=seabbs">seabbs</a>

<!-- markdownlint-enable -->

<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->

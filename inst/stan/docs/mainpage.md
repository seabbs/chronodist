# chronodist Stan functions

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

`chronodist` fits line lists with several event dates per individual, allowing for wrong, missing and not yet happened dates, as an `epidist` model fitted with `brms`.
This documentation covers its Stan functions.
They compute one individual's log-likelihood by summing out the true event dates on a daily grid.
The vectorised lpmf that calls them is in `chronodist_lpmf.stan`, which the R package fills in for each model's delays and events. It builds each delay's daily pmf with the [primarycensored](https://primarycensored.epinowcast.org/stan/) Stan functions.

Each function page gives its purpose, parameters, return value and call graph.
The sources the functions draw on are listed on the group page.

Click [here](https://samabbott.co.uk/chronodist/) to return to the main website.

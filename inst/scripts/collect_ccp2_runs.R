#!/usr/bin/env Rscript
## Combine CirComPara2 runs from the command line (no interactive session
## needed). Run with --help for the options; see ?ccp2tools::collect_ccp2_runs
##
##   collect_ccp2_runs.R -i projects.txt -o combined -t 50
##
## Equivalent to: Rscript -e 'ccp2tools::collect_ccp2_runs_cli()' <options>
ccp2tools::collect_ccp2_runs_cli()

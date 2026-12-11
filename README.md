# Supplementary material for “Classifying maximum likelihood estimates of linear combinations in binomial and Poisson regression”
[Ioannis Kosmidis](https://www.ikosmidis.com)
December 11, 2026

# Directory structure

The directory `code/` contains the R scripts that reproduce all the
numerical experiments in the manuscript

> Kosmidis I (2026). Classifying maximum likelihood estimates of linear
> combinations in binomial and Poisson regression.
> https://arxiv.org/abs/2612.17104

Running those scripts populates the directories `figures/` and `tables/`
with the figures and tables reported in the main text.

The directory `data/` has the data that has been used for the estimates
in Table 3 of
[DOI:10.3389/fchem.2020.00738](https://doi.org/10.3389/fchem.2020.00738).
The data has been downloaded from the repository
[DianaGiurghita/Forensic-Classification](https://github.com/DianaGiurghita/Forensic-Classification).

The Supplementary Material document is at
[`clelic-supplementary.pdf`](clelic-supplementary.pdf).

# R version and contributed packages

All results are reproducible using R version 4.6.1 (2026-06-24) and the
contributed packages

<table style="width:40%;">
<colgroup>
<col style="width: 26%" />
<col style="width: 13%" />
</colgroup>
<thead>
<tr>
<th>Package</th>
<th>Version</th>
</tr>
</thead>
<tbody>
<tr>
<td>brglm2</td>
<td>1.1.1</td>
</tr>
<tr>
<td>detectseparation</td>
<td>0.5.0</td>
</tr>
<tr>
<td>dplyr</td>
<td>1.2.1</td>
</tr>
<tr>
<td>enrichwith</td>
<td>0.6</td>
</tr>
<tr>
<td>focuson</td>
<td>0.5</td>
</tr>
<tr>
<td>ggplot2</td>
<td>4.0.3</td>
</tr>
<tr>
<td>patchwork</td>
<td>1.3.2</td>
</tr>
<tr>
<td>tinytable</td>
<td>0.19.0</td>
</tr>
</tbody>
</table>

The `focuson` R package is available
[here](https://github.com/ikosmidis/focuson).

The `detectseparation` R package is available
[here](https://github.com/ikosmidis/detectseparation).

You can install them by doing

``` r
## install.packages("remotes")
remotes::install_github("ikosmidis/focuson", ref = "6487544")
remotes::install_github("ikosmidis/detectseparation", ref = "6cc743e")
```

# Reproducing the results

## Path

All scripts specify the path to the supplementary material directory as
`base_path`. This is currently set to `.` assuming that the working
directory in R is set to the current `git` repository. If this is not
the case for your setup, you should set `base_path` appropriately.

## Details

The following table lists the R scripts that need to be executed in
order to reproduce the results. The table also lists the outputs from
each script, and their label in the main text.

<table>
<colgroup>
<col style="width: 57%" />
<col style="width: 27%" />
<col style="width: 14%" />
</colgroup>
<thead>
<tr>
<th>Script</th>
<th>Output</th>
<th>Type</th>
</tr>
</thead>
<tbody>
<tr>
<td><a href="code/endometrial.R">endometrial.R</a></td>
<td><a href="figures/endo.pdf">endo.pdf</a></td>
<td>Figure 1</td>
</tr>
<tr>
<td></td>
<td><a href="tables/endo.tex">endo.tex</a></td>
<td>Table 1</td>
</tr>
<tr>
<td><a href="code/alligators.R">alligators.R</a></td>
<td><a href="figures/alli.pdf">alli.pdf</a></td>
<td>Figure 2</td>
</tr>
<tr>
<td></td>
<td><a href="tables/alli.tex">alli.tex</a></td>
<td>Table 2</td>
</tr>
<tr>
<td><a
href="code/biosa-etal-2020-Table3-4.R">biosa-etal-2020-Table3-4.R</a></td>
<td></td>
<td>Console output</td>
</tr>
</tbody>
</table>

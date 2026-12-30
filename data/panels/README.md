# Panels

A panel assigns each sample to a population, so results can be
stratified. The format is the 1000 Genomes sample panel: whitespace
separated, one sample per line, columns sample, population,
super-population, sex. A header line is optional.

`example.panel` is eight samples, for the worked example only.

To obtain the real panel:

```sh
curl -O https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
```

Super-population labels are a coarse and contested summary of population
structure. They are used because they are what the reference panels
carry and because the finer labels leave too few samples per group to
support a useful interval. They are not biological categories. Report
the population-level breakdown alongside them wherever counts allow.

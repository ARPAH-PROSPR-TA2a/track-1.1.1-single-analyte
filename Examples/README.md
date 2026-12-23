# Simulated examples

All participant identifiers, sample identifiers, demographic characteristics, clinical measurements, outcomes and omics measurements in these examples are simulated.

The DNAm, proteomics and metabolomics examples share 48 fictional participants
with baseline and two follow-up visits. Each combination of sex and treatment
has 12 participants. Each assay has 60 analytes. The generator uses the two
bundled public probe lists for DNAm names and simulates values directly on
the M-value or log2 scale.

Run these commands from the repository root. The first overwrites the four
inputs in `Examples/ExampleData/`. The second verifies the saved inputs against
a fresh simulation without changing any files.

```sh
Rscript --vanilla Examples/generate_example_data.R
Rscript --vanilla Examples/generate_example_data.R --check
```

To rebuild the results, reports and plots in `ExampleResults/` and
`ExampleFigures/`, run the following from the repository root.

```sh
cd Examples
Rscript --vanilla run_DNAm_example.R
Rscript --vanilla run_proteomics_example.R
Rscript --vanilla run_metabolomics_example.R
```

The [multi-arm example](run_multiarm_example.R) generates its own simulated
data in memory. Run it separately with `Rscript --vanilla run_multiarm_example.R`
from this directory.

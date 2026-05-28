# Merge TAD Boundaries from Multiple Samples

This folder contains the computational pipeline used to merge TAD boundaries from multiple samples.

---

## Preparation

Before running this pipeline, set the required parameters in:

```bash
./bin/run.sh
```

The main parameters include:

- The working directory
- The tool used to identify TADs:
  - `DomainCaller`
  - `InsulationScore`
- The path to the reference genome
- Whether to generate k-mers

For other parameters, default values are provided. You can modify them according to your own requirements.

---

## Input Files

Before running the pipeline, place the original TAD files or TAD boundary files into the specified input folder required by the pipeline.

Please check the parameter settings in:

```bash
./bin/run.sh
```

to make sure the input folder is correctly specified.

---

## Run the Pipeline

After setting the parameters and preparing the input files, run the pipeline using the following command:

```bash
bash ./bin/run.sh
```

---

## Note

Frequent k-mers from TAD boundaries were extracted using **Jellyfish**.

The results may vary slightly when the analysis is performed at different times.

The 1,114 k-mers used in this study are provided in the `data/` folder.

You can compare your generated results with the results provided in the `processed_TAD_boundary/` folder.

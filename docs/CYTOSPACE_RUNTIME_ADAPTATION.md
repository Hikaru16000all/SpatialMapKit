# CytoSPACE runtime adaptation

SpatialMapKit keeps the CytoSPACE v1.1.0 Python and Seurat workflow in one isolated environment. Its dependency lock follows the [upstream v1.1.0 environment](https://github.com/digitalcytometry/cytospace/blob/v1.1.0/environment.yml), with one deliberate change: OR-Tools is pinned to `9.3.10497` instead of upstream's `9.2.9972`.

## Reason and evidence

On 2026-11-29, the PyPI JSON endpoint for `ortools==9.2.9972` returned HTTP 404. The pinned `9.3.10497` package installed in the project's Python 3.9 environment, where `cytospace==1.1.0`, `ortools.graph.pywrapgraph`, and the 58-package dependency check all passed. CytoSPACE 1.1.0 imports `ortools.graph.pywrapgraph`; OR-Tools 9.4 moved that module, so 9.4 is not a substitute for this adapter.

The adapter invokes CytoSPACE with `solver_method="lap_CSPR"`. A dependency-version change can affect solver behavior, so these import checks establish runtime compatibility only. They do not establish identical assignments, objective values, resource use, or scientific qualification. The first real-slice producer attempt failed before the fraction estimator because its selected environment had no `Rscript`; the revised combined environment has not yet been created and exercised end to end.

## Reproduction and reporting

Create the environment from the repository root using the commands in [capacity and sampling](site/capacity_and_sampling.md). Before exporting mapping inputs, verify that its Python imports CytoSPACE and `ortools.graph.pywrapgraph`, and that its Rscript reports Seurat 3.2.3 and the estimator's required packages. The registered operation performs the R-package preflight before writing the dense TSV inputs.

Any result from this lock must identify the OR-Tools version and be described as a dependency-adapted CytoSPACE run. Do not attribute it to the exact upstream v1.1.0 environment until an upstream-version comparison is possible. No mapping result or qualification is claimed by this adaptation record.

# Data and release boundaries

All public PNGs are generated from R/synthetic_data.R. Its seed and arbitrary generative
parameters are public. It reads no Generation Scotland data, saved fitted objects,
estimated coefficients, original density grids or private summaries. IDs start with SIM_.
The public graphs are explicitly labelled synthetic and must not be described as study findings.

The repository retains actual R source, with identifiers, dataset-specific count assertions
and machine paths externalized. It excludes real CSVs, serialized model objects, source
ZIPs, row-level predictions, exclusion membership, local progress logs, presentation files
and unpublished result tables. The Git ignore rules supplement an explicit file review;
they are not a guarantee that any arbitrary new file is safe to publish.

Public availability of source code does not authorize access to study data. The relevant
data-access agreement and publication/release process still apply to real research outputs.
The synthetic cover is suitable for sharing this methods portfolio; actual study figures
require clearance before being added.

The inherited code is presented for review without asserting a new open-source license
or redistribution rights that have not been confirmed. Third-party R packages retain
their own licenses. No participant data are licensed or distributed here.

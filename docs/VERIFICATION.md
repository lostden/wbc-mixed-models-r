# Public-release verification

Verified locally on 8 December 2026.

- The 21 research scripts are retained from the actual R analysis and figure
  workflows. Public changes are described in SOURCE_MAP.md.
- All 28 R files parse. The tests verify deterministic invented data, the direct-age
  and midyear definitions, four-cell shares and the eight primary specifications.
- The original eight-model script executed on synthetic input: eight ML mixed models,
  with its original formulas and optimizer settings. No real research model was refitted.
- Eleven public PNGs were generated in R and visually checked, including a
  1280 x 640 contour cover, eight individual contours and two overviews.
- Eight figure checks passed for synthetic-only IDs, all observations inside the
  displayed ranges, closed contours above the lowest simulated observation, and
  agreement of matrix-based predictions with predict().
- Matching female/male ranges are used for each cell. Eosinophil and monocyte
  axes are logarithmic; responses and KDE coordinates remain percentage points.

## Runtime and honest limits

The executed demo used R 4.6.2, lme4 2.1.0, Matrix 1.7.6 and MASS 7.3.66,
with Cairo graphics. The synthetic female eosinophil fit was singular; its
boundary diagnostic was retained. The other seven synthetic fits were nonsingular.
These diagnostics concern the invented example, not the private research models.
One compatibility notice reports that nobars has moved to the reformulas package.
Neither the diagnostic nor the notice was hidden or treated as scientific evidence.

The large search, historical analyses, original figure-history chain and research
rollback were syntax checked but not executed for this release. They require
authorized private inputs and configuration. This repository is not an external
validation of the research, and the synthetic fits do not validate its conclusions.

Generated datasets, model objects, detailed local logs and sessionInfo remain in
Git-ignored runs/. Only source, documentation, specifications without estimated
results and the deliberately synthetic PNGs are included in the public release.

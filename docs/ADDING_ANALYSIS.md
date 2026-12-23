# Adding an analysis feature

1. Create one module under `src/a1_analysis/plugins/`.
2. Implement `name`, `prepare(resources)`, `sample(frame)`, and `finalize()`.
3. Add an `AnalysisDefinition` and dependencies in `registry.py`.
4. Instantiate it in `plugins/__init__.py`.
5. Add only its feature-specific flags; put shared flags in the common parser.
6. Add pure formulas to a non-plugin module and test them without MDAnalysis.
7. Add plugin selection/collision tests and a trajectory fixture test.
8. Document metric names, units, formulas, missing-value meaning, and expected
   scaling cost.

`prepare` may create selections and allocate arrays but must not scan the full
trajectory. `sample` must use the supplied `FrameContext` for xi, box, peptide
coordinates, membrane reference, and area. It must not independently recompute
those values. `finalize` must not read the trajectory.

Return namespaces are checked for collisions. Stable metric names should carry
their physical meaning and unit when ambiguity is possible. Do not reuse a name
for a changed estimator.

For an expensive feature, consider dependencies carefully. A dependency should
mean shared data is scientifically required, not merely convenient. The engine
constructs one instance even if several requested aliases depend on it.


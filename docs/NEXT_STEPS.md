# Next steps: from a mechanism proposal to a testable comparison

5 November 2026. Proposed work packages for the group; owners and deadlines are unassigned. This is an execution plan, not a claim that the proposed research has been completed.

## First meeting: decisions and deliverables

Agree one molecular candidate and physical action, the input data that can realistically be obtained, and a division of work. Preserve a minimum viable presentation based on existing verified results while developing the extension. Do not make the talk depend on completing a whole-chromosome MD simulation.

## W0 — Reproduce the current baseline

**Ready to run.** Start from `START_HERE.md` and `analysis/collective_capture/README.md`. Use the checksum-checked setup command with the 5 November release archive. It must not execute notebook cells or silently replace modified local inputs.

**Completion evidence:** saved environment versions, input checksum, the scoped test log and regenerated result tables. Record whether a result is a new simulation, reprocessing of saved trajectories or reproduction of exported statistics. This handoff passed eight new setup tests and sixteen retained audit tests; it does not claim a full repository run.

## W1 — Fix source and observable provenance

**Open.** Reconcile the supplied April 2025 paper/supplement with the originally linked v2. Obtain the authors' original model-summary HDF5 and, for ensemble questions, configurations. Verify the intended dataset, strand labels, coordinate indexing, physical length conversion and initial-state denominator. Do not treat an unavailable file as inspected.

**Deliverable:** an input manifest listing version, identifier, checksum, observable, coordinate conventions and extraction command. Existing project exports remain labelled as such until matched to the original input.

**Fallback:** use the retained checksum-verified means for a conditional 40-kb test and state the limitation. Do not invent multiscale validation from a changed averaging window or infer uncertainty from the smoothness of a mean profile.

## W2 — Choose one mechanical mechanism and write its contract

**Recommended next research task.** For a GapR-specific model, prioritise a clearly defined catalytic/topology-regulation route. A bending, stiffening or loop-stabilising action for another NAP is a distinct alternative. The current Gaussian capture calculation is an inverse-requirement audit, not a physical loop simulator.

Before running a new model, document: reference DNA/domain geometry; boundary conditions; force, torque or imposed-turn control; signed initial torsional state; protein count/site capacity; kinetic inputs; each free parameter; what is resolved and what is effective. Specify parent/daughter transfer rather than silently deleting stress.

**Deliverable:** a short model contract with parameter-source table. Mark each item 'measured in matched conditions', 'literature-motivated but transferred', 'fitted', or 'hypothetical'. An in-vitro stimulation factor is not an in-vivo total-clearance rate. A 500-complex snapshot normalisation is not biochemical calibration.

**Stop/revise criterion:** if geometry still requires a new unconstrained gain for every time or arm, describe the work as phenomenological rather than a sufficient molecular explanation.

## W3 — Controlled geometry and common observation operator

**Proposed, not implemented by this handoff.** Compare protein-free DNA with the one chosen physical action on the same domain. A torsional model must state whether twist and writhe are resolved; a scalar effective-load ODE is not an explicit topological simulation.

Measure the ensemble mean Euclidean endpoint distance. Keep both absolute baseline and relative change. Use the same genomic endpoints before/after replication, retain the distinction between 40-kb endpoint separation and averaging intervals, and report both chromosome arms separately when comparing with source profiles.

**Required controls:** action disabled, matched initial state, matched protein amount, boundary/size sensitivity, numerical refinement, and conservation appropriate to the stipulated model. For stochastic simulations, distinguish Monte Carlo uncertainty from biological uncertainty. Respect sampling correlation.

**Deliverable:** one model-to-observable result with raw outputs, assumptions and at least one informative unsuccessful control. Initial-structure constraints matter: approaching a vanishing denominator in a relative-distance fit is not free physical amplification.

## W4 — Structural prediction benchmark

**Existing infrastructure; integrated test open.** Retain uniform-background, fixed-genomic persistence and mean-contrast persistence comparators; include a fork-frame template where meaningful. Use one consistent parameter set rather than separate gains for each arm/time.

The 45/60-minute data have already been examined and are suitable for retrospective transfer, not a blind holdout. Before claiming a stronger prediction, select a previously unused endpoint scale or condition and record the selection before inspecting it.

**Deliverable:** common-observable error table, all arms/conditions, fitted-parameter accounting and exact training/evaluation split. A failure of a specified model is useful; it does not disprove the entire NAP class.

## W5 — Presentation freeze

**Ready material:** paper framing, source-statistic reproduction, conservative recruitment, count/amplitude audit and protocol counterexample. The visual deck is not updated by this handoff. The eight-minute route in `START_HERE.md` is a proposed allocation requiring rehearsal.

Choose one central extension. Keep detailed source/sink balances, mechanically equivalent force laws, small-loop accounting and exploratory alternatives in backup unless they answer the main question. Do not claim novelty from a notation change or a large number of tests.

## Lower-priority branches retained

- **Inference robustness:** ensemble reweighting/covariance calculations require actual configurations, not mean curves.
- **Sequence/transcription heterogeneity:** first reconcile genome build, experimental conditions and fork registration; use spatially blocked controls rather than independent-locus significance tests. No genomic association is claimed completed.
- **Additional load models:** develop only when they address a specific mismatch in the common structural readout.
- **Whole-chromosome MD:** expand only after the minimal comparison exposes a needed physical ingredient; do not assume a generic simulation is novel.

## Team decision record (fill after discussion)

- Selected mechanism and why: not yet agreed.
- Source and parameter review owner: not assigned.
- Code/reproduction owner: not assigned.
- Structural-comparison owner: not assigned.
- Presentation owner and next review date: not assigned.
- First result that would change our preferred explanation: to be specified.

[Research assessment](research_priorities_20261105.md) · [Scope](../PROJECT_SCOPE.md) · [Scientific record](https://docs.google.com/document/d/1LNOUIqiOGy5YaHzvDvolrYv2Q8FcbrZSsT0eOIjE5Y4/edit).

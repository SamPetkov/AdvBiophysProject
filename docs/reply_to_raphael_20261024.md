# Draft reply to Raphaël — not sent

I agree that we should first understand and reproduce the NAP model rather than treat the AI document as established. There is now a self-contained implementation with conservation checks and controls, so we can reuse it without starting from scratch. The main correction is that it predicts protein occupancy, not directly chromosome extension: we cannot yet conclude that it works qualitatively but fails quantitatively for the deformation.

Adding torsional effects is useful, but we should test whether the compression/extension signs survive rather than build them in. Binding can change stiffness as well as contour length, and occupancy-dependent topoisomerase activity can oppose direct compaction. We now have controlled calculations showing the difference between a localized occupancy response and a calibrated geometric prediction. The fork-speed calculation also suggests a way to distinguish recovery from transport/removal mechanisms.

For MD, I would give it a specific question: test the occupancy-to-geometry relation, or identify which ingredients make local extension reduce sister separation. A short controlled polymer simulation may be enough. It would not independently validate a mechanical law simply to impose that same law on a polymer.

We can keep the broader explorations for the project and paper, then present the strongest supported result. The current deck uses about one minute on Harju and seven minutes on our calculations, with the other directions and caveats in backup. The first data input for a quantitative comparison is the authors' processed local-extension HDF5, not raw sequencing reads. No biological fit is claimed in the present release.

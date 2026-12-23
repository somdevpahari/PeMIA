# Publication checklist

The [PeMIA repository](https://github.com/somdevpahari/PeMIA) is private. The [MIT license](../LICENSE) applies to the software. No public release or DOI is implied.

## Before sharing

1. Confirm any applicable institutional and funding conditions before public distribution. Check the status of external data and third-party parameters separately. Keep credentials, local storage paths and unreviewed laboratory inputs outside the repository.
2. Run the full [test guide](testing.md) and both real examples. Check signed coordinates, full-system atom counts, residue 8, and window assignments. Preserve the test report. Verify any embedded directory names in TPR files before redistribution.
3. The repository root contains 1.4.0 and its installation wheel in `dist/`. Keep the two historical packages in `production/` fixed. Make subsequent scientific changes in a new version. Before public release, review the system metadata, the measured depths in `selection/windows.csv` and the included backbone example.
4. Preserve matching TPR/XTC example pairs and the dense pull series as a small, versioned dataset with a checksum and download instructions. Keep large trajectories out of ordinary Git. Use an anonymous reviewer-accessible link if the record is private during assessment and confirm timing with the journal where necessary.
5. Deposit the simulation inputs and output trajectories or representative clustered structures from the large trajectories in a DOI-granting repository. Include machine-readable settings, starting coordinates, special residue definitions, analysis outputs, figures and scripts, setup and WHAM commands, histograms and pull data as appropriate. Point to the original force field version and lawful acquisition instructions where needed. A simulation-input collection must go beyond the representative-frame output.
6. For a public versioned release, record the Git revision and the code archive DOI. An independent Zenodo upload also works without GitHub integration. Update [CITATION.cff](../CITATION.cff) with the version of the published archive and DOI once assigned. Reference both the deposited code and the matching dataset in the paper. Check the links as a reader and as a reviewer before stating that access is available.

## Availability language to adapt once the deposits exist

> The PeMIA archive at [software DOI] contains the current 1.4.0 software and the study releases 1.1.0 (LTX-315 in POPE:POPG) and 1.3.3 (remaining 14 systems), with analysis settings, tests and examples. The simulation inputs, custom parameter files, WHAM data, processed observables and representative structures are available at [data DOI]. Owing to the size of the complete trajectories, the deposition includes full-system frames selected by clustering each umbrella window, with frame assignments, populations and corresponding topologies. The accompanying methods describe the selection procedure and identify the analyses that require the original time series.

Only retain items actually deposited. Describe any remaining access restrictions and how they affect reproducibility. Do not promise access to raw data without laboratory approval.

## Sources

- [JCIM author guidelines](https://researcher-resources.acs.org/publish/author_guidelines?coden=jcisd8)
- Merz et al., [Method and Data Sharing and Reproducibility of Scientific Results](https://doi.org/10.1021/acs.jcim.0c01389)
- Soares et al., [Guidelines for Reporting Molecular Dynamics Simulations in JCIM Publications](https://doi.org/10.1021/acs.jcim.3c00599)
- [GitHub guide to software archiving and Zenodo](https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content)

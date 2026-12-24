# Publication checklist

The [v1.4.0 tag](https://github.com/somdevpahari/PeMIA/tree/v1.4.0) identifies the software snapshot. The [MIT license](../LICENSE) applies to the software. Record software and data deposits separately.

## Verify the frozen snapshot

From a clone with the release tag, check out the snapshot in a separate directory. Use a fresh directory name and the [test environment](testing.md).

```bash
git worktree add --detach ../PeMIA-v1.4.0 refs/tags/v1.4.0
cd ../PeMIA-v1.4.0
git rev-parse HEAD
sha256sum --check --quiet SHA256SUMS
bash tools/test_all.sh --full
```

Record the full revision and [wheel digest](../validation/cpu-results.json). Keep the tag fixed. Use a new version for subsequent changes.

## Before sharing

1. Confirm any applicable institutional and funding conditions before public distribution. Check the status of external data and third-party parameters separately. Keep credentials, local storage paths and unreviewed laboratory inputs outside the repository.
2. Follow the [test guide](testing.md). If you have access to the original data, run the [two short examples](study.md) and record their outcomes separately. Check signed coordinates, full-system atom counts, residue 8, and window assignments. Preserve the test report. Verify any embedded directory names in TPR files before redistribution.
3. The repository root contains 1.4.0 and its installation wheel in `dist/`. Preserve the [study tag](study.md) and its recorded package assignments. Make subsequent scientific changes in a new version. Before changing visibility, review the measured depths in [the manifest](../selection/windows.csv), the [backbone excerpt](../examples/backbone_example.pdb), the [endpoint sensitivity table](UPGRADE_1.4.0.md), all branches and tags, commit history and Actions logs. Removing a file from the latest checkout leaves its earlier revisions in Git history.
4. Preserve matching TPR/XTC example pairs and the dense pull series as a small, versioned dataset with a checksum and download instructions. Keep large trajectories out of ordinary Git. Use an anonymous reviewer-accessible link if the record is private during assessment and confirm timing with the journal where necessary.
5. Deposit the simulation inputs and output trajectories or representative clustered structures from the large trajectories in a DOI-granting repository. Include machine-readable settings, starting coordinates, special residue definitions, analysis outputs, figures and scripts, setup and WHAM commands, histograms and pull data as appropriate. Point to the original force field version and lawful acquisition instructions where needed. A simulation-input collection must go beyond the representative-frame output.
6. For a public versioned release, record the Git revision and the code archive DOI. A service such as Figshare or Zenodo can hold an independent archive. Add a confirmed DOI to the citation metadata in a later commit and preserve the tagged files. Reference both the deposited code and the matching dataset in the paper. Check the links as a reader and as a reviewer before stating that access is available.

## Availability language to adapt once the deposits exist

> The PeMIA archive at [software DOI] contains PeMIA 1.4.0 and a separately archived study snapshot, with analysis settings, tests and examples. The simulation inputs, custom parameter files, WHAM data, processed observables and representative structures are available at [data DOI]. Owing to the size of the complete trajectories, the deposition includes full-system frames selected by clustering each umbrella window, with frame assignments, populations and corresponding topologies. The accompanying methods describe the selection procedure and identify the analyses that require the original time series.

Only retain items actually deposited. Describe any remaining access restrictions and how they affect reproducibility. Do not promise access to raw data without laboratory approval.

## Sources

- [JCIM author guidelines](https://researcher-resources.acs.org/publish/author_guidelines?coden=jcisd8)
- Merz et al., [Method and Data Sharing and Reproducibility of Scientific Results](https://doi.org/10.1021/acs.jcim.0c01389)
- Soares et al., [Guidelines for Reporting Molecular Dynamics Simulations in JCIM Publications](https://doi.org/10.1021/acs.jcim.3c00599)
- [GitHub guide to software archiving and Zenodo](https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content)

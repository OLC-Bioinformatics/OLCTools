# Conda package releases

OLCTools Conda packages are built and published by the
`Build, Publish and Release Conda Package` GitHub Actions workflow.

## Creating a release

1. Update the version in `setup.py` and merge the release changes into `main`.
2. Create a GitHub release from the corresponding version tag, using the
   `v` prefix (for example, `v1.4.1`).
3. Confirm that the workflow completes successfully in the repository's
   Actions tab.
4. Confirm that the package is available from the `olcbioinformatics` Conda
   channel before updating downstream environment files.

The workflow takes the package version from the release tag, builds the recipe
in `recipes/`, and uploads the resulting package as a workflow artifact. If the
`OLCBIOINFORMATICS_ANACONDA_API_TOKEN` repository secret is configured, it also
publishes the package to the `olcbioinformatics` Anaconda channel.

The workflow requires the repository's GitHub Actions policy to allow
`actions/checkout`, `actions/upload-artifact`, and
`conda-incubator/setup-miniconda`.

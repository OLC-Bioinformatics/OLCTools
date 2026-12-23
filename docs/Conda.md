# Conda package releases

OLCTools Conda packages are built and published by the
`Build, Publish and Release Conda Package` GitHub Actions workflow in
`.github/workflows/publish.yml`. The workflow runs when a GitHub release is
created.

## Before creating a release

- Update the version in `setup.py` to match the release tag without its `v`
  prefix. For example, tag `v1.4.4` requires package version `1.4.4`.
- Merge the release commit into `main` before creating the tag and release.
- In repository or organization Actions settings, allow these actions as
  **separate patterns**:
  - `actions/checkout@*`
  - `actions/upload-artifact@*`
  - `conda-incubator/setup-miniconda@*`

Putting multiple patterns into one newline-separated entry does not allow each
action; GitHub treats that entry as one pattern.

## Creating and checking a release

Create a GitHub release from a version tag using the `v` prefix. The workflow
uses that tag to set the package version, builds the recipe in `recipes/`, and
uploads the resulting package as a workflow artifact. If the
`OLCBIOINFORMATICS_ANACONDA_API_TOKEN` repository secret is configured, it
also publishes the package to the `olcbioinformatics` Anaconda channel. Without
the secret, the workflow skips the channel upload.

Check the workflow run in the repository's Actions tab. Confirm both that the
build completed and that the package is available from the Conda channel before
updating downstream environment files.

## Troubleshooting

If `setup-miniconda` fails with `No installed conda 'base' environment found`,
configure the action to install a distribution by setting
`miniconda-version: "latest"` (or `miniforge-version: "latest"`) in its `with`
inputs.

If the build succeeds but the artifact or channel upload reports that no
package was found, make sure `conda build` writes to the directory used by
`CONDA_PKG_PATH`. For `actions/upload-artifact`, use the GitHub Actions
expression `${{ env.CONDA_PKG_PATH }}`; shell-style `$CONDA_PKG_PATH` is not
expanded in action inputs.

If a run fails at startup because an action is not allowed, fix the Actions
allowlist before triggering another run. GitHub may mark a startup-failure run
as non-rerunnable. This workflow is triggered by release creation, so if that
release cannot be rerun, create a new release with a new version tag after
correcting the policy; do not reuse the existing release tag or an already
published package version.

# ClipKIT guide for agents

ClipKIT focuses on multiple sequence alignment trimming. For broader analysis of trees, alignments, or comparative traits, see [PhyKIT](https://github.com/JLSteenwyk/PhyKIT).

## Find the right reference

Start with the [documentation index](docs/llms.txt). The [version file](clipkit/version.py) identifies this checkout. Published documentation and the installed package may correspond to different releases. When answering a version-specific question, identify the version and use the matching source or release.

- [Python API overview](API_USAGE.md) describes the Python interface. The public API lives in [clipkit/api.py](clipkit/api.py).
- [CLI reference](docs/advanced/index.rst) describes the command line. Check [clipkit/parser.py](clipkit/parser.py) for the definitions in this checkout.
- [Release notes](CHANGELOG.md) distinguish changes across versions.

## Cite the project

Use [CITATION.cff](CITATION.cff) for the preferred publication and [the repository](https://github.com/JLSteenwyk/ClipKIT) for source attribution. Cite a release or commit when describing version-specific behavior.

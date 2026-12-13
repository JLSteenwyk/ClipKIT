# ClipKIT — Multiple sequence alignment trimming for phylogenetics

ClipKIT is a command-line tool for trimming multiple sequence alignments (MSAs) of DNA and protein sequences for phylogenetic inference.

<p align="center">
  <a href="https://github.com/jlsteenwyk/clipkit">
    <img src="https://raw.githubusercontent.com/JLSteenwyk/ClipKIT/main/docs/_static/img/logo.jpg" alt="ClipKIT logo" width="400">
  </a>
  <p align="center">
    <a href="https://jlsteenwyk.com/ClipKIT/">Docs</a>
    ·
    <a href="https://github.com/jlsteenwyk/clipkit/issues">Report Bug</a>
    ·
    <a href="https://github.com/jlsteenwyk/clipkit/issues">Request Feature</a>
  </p>
    <p align="center">
        <a href="https://github.com/JLSteenwyk/ClipKIT/actions" alt="Build">
            <img src="https://img.shields.io/github/actions/workflow/status/JLSteenwyk/ClipKIT/ci.yml?branch=main">
        </a>
        <a href="https://codecov.io/gh/jlsteenwyk/clipkit" alt="Coverage">
          <img src="https://codecov.io/gh/jlsteenwyk/clipkit/branch/main/graph/badge.svg?token=0J49I6441V">
        </a>
        <a href="https://github.com/JLSteenwyk/ClipKIT/graphs/contributors" alt="Contributors">
            <img src="https://img.shields.io/github/contributors/JLSteenwyk/ClipKIT">
        </a>
        <a href="https://bsky.app/profile/jlsteenwyk.bsky.social" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/Bluesky-0285FF?logo=bluesky&logoColor=fff">
        </a>
        <a href="https://x.com/jlsteenwyk" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/%40jlsteenwyk-000?logo=x&amp;logoColor=fff" alt="@jlsteenwyk on X">
        </a>
        <br />
        <a href="https://pepy.tech/badge/clipkit">
          <img src="https://static.pepy.tech/personalized-badge/clipkit?period=total&units=international_system&left_color=grey&right_color=blue&left_text=PyPi%20Downloads">
        </a>
        <a href="https://anaconda.org/bioconda/clipkit">
          <img src="https://img.shields.io/conda/dn/bioconda/clipkit?label=bioconda%20downloads" alt="Bioconda Downloads">
        </a>
        <a href="https://usegalaxy.eu/root?tool_id=clipkit">
          <img src="https://img.shields.io/badge/usegalaxy-.eu-brightgreen" alt="Run ClipKIT on the European Galaxy server">
        </a>
        <a href="https://lbesson.mit-license.org/" alt="License">
            <img src="https://img.shields.io/badge/License-MIT-blue.svg">
        </a>
        <br />
        <a href="https://github.com/JLSteenwyk/ClipKIT/actions/workflows/ci.yml">
            <img src="https://img.shields.io/badge/Python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-blue" alt="Supported Python versions: 3.12, 3.13, 3.14, and 3.15">
        </a>
        <a href="https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001007">
          <img src="https://zenodo.org/badge/DOI/10.1371/journal.pbio.3001007.svg">  
        </a>   
    </p>
</p>

[Installation](https://jlsteenwyk.com/ClipKIT/getting_started/) · [Trimming modes](https://jlsteenwyk.com/ClipKIT/advanced/) · [Benchmarks](https://jlsteenwyk.com/ClipKIT/performance_assessment/) · [FAQ](https://jlsteenwyk.com/ClipKIT/frequently_asked_questions/) · [Run ClipKIT in a browser](https://clipkit.genomelybio.com/)

## Resources for agents

[Agent guide](https://github.com/JLSteenwyk/ClipKIT/blob/main/AGENTS.md) · [Documentation index](https://github.com/JLSteenwyk/ClipKIT/blob/main/docs/llms.txt) · [Python API](https://github.com/JLSteenwyk/ClipKIT/blob/main/API_USAGE.md)

## How to cite ClipKIT

Steenwyk et al. (2020). [ClipKIT: A multiple sequence alignment trimming software for accurate phylogenomic inference](https://doi.org/10.1371/journal.pbio.3001007). *PLOS Biology*.

[Download citation](https://jlsteenwyk.com/ClipKIT/CITATION.cff) · [Compare related tools and papers](https://jlsteenwyk.com/ClipKIT/other_software/)

Release automation details are documented in [RELEASE.md](RELEASE.md).

<br />

## Quick Start

```shell
# install
pip install clipkit
# run
clipkit input.fa

# mask all in-frame stops in a codon-aligned nucleotide MSA
clipkit coding.fa --codon --sequence_type nt --remove_stop_codons all

# fractionally weight IUPAC ambiguity symbols in entropy/composition analyses
clipkit ambiguous.fa --sequence_type nt --ambiguity_handling fractional
```

ClipKIT handles recognized IUPAC ambiguity symbols conservatively by default:
they are treated as missing evidence and contribute to the effective
unavailable fraction used by gap-based modes. Use `fractional` to distribute
them across possible states for entropy, composition, and the clade-entropy
part of heterotachy analysis, or `literal`
for legacy behavior. Configured gap characters take precedence, and alignment
symbols are never rewritten. See the
[ambiguity-handling documentation](https://jlsteenwyk.com/ClipKIT/advanced/#ambiguity-handling)
for the full nucleotide/protein mappings and mode-specific behavior.

The same operation is available through the Python API:

```python
from clipkit import clipkit

trim_run, stats = clipkit(
    input_file_path="coding.fa",
    mode="gappy",
    gaps=0.9,
    sequence_type="nt",
    codon=True,
    remove_stop_codons="all",
)
print(trim_run.stop_codon_masking.summary)
```

**eComp archives**

ClipKIT can trim Evolutionary Compression (`.ecomp`) archives directly. Simply
pass the `.ecomp` file to the CLI, and ClipKIT will unpack its metadata sidecar
and native payload before trimming the alignment. Archives encoded with zstd
require the optional [`zstandard`](https://pypi.org/project/zstandard/) module;
all other payload encodings work out of the box. By default the trimmed
alignment is written back as an `.ecomp` archive (with a gzip fallback payload);
specify `-of fasta` if you prefer a text format.

<br />

**Installation**

ClipKIT supports Python 3.12 through 3.15.

**If you are having trouble installing ClipKIT, please contact the lead developer, Jacob L. Steenwyk, via [email](https://jlsteenwyk.com/contact.html) or [twitter](https://twitter.com/jlsteenwyk) to get help.**

To install using *pip*, we strongly recommend building a virtual environment to avoid software dependency issues. To do so, execute the following commands:
```shell
# create virtual environment
python -m venv venv
# activate virtual environment
source venv/bin/activate
# install clipkit
pip install clipkit
```
**Note: the virtual environment must be activated to use *clipkit*.**

After using ClipKIT, you may wish to deactivate your virtual environment and can do so using the following command:
```shell
# deactivate virtual environment
deactivate
```

<br />

Similarly, to install from source, we strongly recommend using a virtual environment. To do so, use the following commands:
```shell
# download
git clone https://github.com/JLSteenwyk/ClipKIT.git
cd ClipKIT/
# create virtual environment
python -m venv venv
# activate virtual environment
source venv/bin/activate
# install
make install
```
To deactivate your virtual environment, use the following command:
```shell
# deactivate virtual environment
deactivate
```
**Note: the virtual environment must be activated to use *clipkit*.**

<br />

To install via anaconda, execute the following command:

``` shell
conda install bioconda::clipkit
```
Visit here for more information: https://anaconda.org/bioconda/clipkit

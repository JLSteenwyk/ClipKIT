from os import path
from setuptools import setup, find_packages

here = path.abspath(path.dirname(__file__))

with open(path.join(here, "README.md"), encoding="utf-8") as f:
    long_description = f.read()


def _read_version():
    version_ns = {}
    with open(path.join(here, "clipkit", "version.py"), encoding="utf-8") as f:
        exec(f.read(), version_ns)
    return version_ns["__version__"]

CLASSIFIERS = [
    "Operating System :: OS Independent",
    "Intended Audience :: Science/Research",
    "Programming Language :: Python",
    "Programming Language :: Python :: 3.12",
    "Programming Language :: Python :: 3.13",
    "Programming Language :: Python :: 3.14",
    "Programming Language :: Python :: 3.15",
    "Topic :: Scientific/Engineering",
]

REQUIRES = [
    "biopython>=1.82; python_version < '3.13'",
    "biopython>=1.84; python_version >= '3.13'",
    "numpy>=1.26.0,<2.1; python_version == '3.12'",
    "numpy>=2.0.0,<2.2; python_version == '3.13'",
    "numpy>=2.3.3; python_version >= '3.14'",
]

setup(
    name="clipkit",
    description="ClipKIT is a command-line tool for trimming multiple sequence alignments (MSAs) of DNA and protein sequences for phylogenetic inference.",
    keywords=["phylogenetics", "phylogenomics", "multiple sequence alignment", "alignment trimming"],
    project_urls={
        "Documentation": "https://jlsteenwyk.com/ClipKIT/",
        "Issues": "https://github.com/JLSteenwyk/ClipKIT/issues",
        "Publication": "https://doi.org/10.1371/journal.pbio.3001007",
    },
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="Jacob L. Steenwyk",
    author_email="jlsteenwyk@gmail.com",
    url="https://github.com/jlsteenwyk/clipkit",
    packages=find_packages(exclude=["tests", "tests.*"]),
    classifiers=CLASSIFIERS,
    entry_points={"console_scripts": ["clipkit = clipkit.cli:main"]},
    version=_read_version(),
    include_package_data=True,
    install_requires=REQUIRES,
    python_requires=">=3.12",
)

## push new version to pypi
# rm -rf dist build *.egg-info
# python -m build
# twine check dist/*
# twine upload dist/* -r pypi

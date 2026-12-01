# ClipKIT documentation

This directory contains the Sphinx source for the [online documentation](https://jlsteenwyk.com/ClipKIT/). The main page is `index.rst`, the advanced CLI guide is `advanced/index.rst`, and the changelog is `change_log/index.rst`. CLI behavior and option defaults are defined in `clipkit/parser.py`; if the documentation and `clipkit --help` differ, the CLI help is authoritative.

To build the documentation locally:

```shell
python -m venv .venv
source .venv/bin/activate
python -m pip install -r docs/requirements.txt
make -C docs html
```

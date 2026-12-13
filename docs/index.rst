.. _clipkit:

.. rst-class:: docs-home

Trim multiple sequence alignments
=================================

.. container:: docs-intro

   ClipKIT trims alignments for phylogenetic inference using gap content,
   site informativeness, and other alignment properties.

   .. container:: docs-home-actions

      `Run in your browser <https://clipkit.genomelybio.com/>`__

Quick Start
-----------

Install ClipKIT with Python 3.12–3.15. Download the :download:`example alignment <getting_started/example.fa>`
and run the commands from the directory containing that file.

.. container:: docs-first-command

   .. code-block:: shell

      python -m pip install clipkit
      clipkit example.fa -m gappy -g 0.5

This writes ``example.fa.clipkit`` with 10 of the original 12 sites.
If you omit the mode and threshold, ClipKIT uses ``smart-gap``.
See :doc:`the installation guide <getting_started/index>` for virtual environments,
Bioconda, and source installs.

Explore the docs
----------------

.. container:: docs-paths

   :doc:`Choose a trimming mode <advanced/index>`
      Compare modes and look up options for inputs, output, and reports.

   :doc:`Evaluate trimming performance <performance_assessment/index>`
      Review the published benchmarks and see how smart-gap works.

   :doc:`Find answers to common questions <frequently_asked_questions/index>`
      Find guidance on sequence types, gap characters, and installation.

Citation
--------

If you use ClipKIT, cite Steenwyk et al. (2020), *ClipKIT: a multiple sequence
alignment trimming software for accurate phylogenomic inference*, PLOS Biology,
`doi:10.1371/journal.pbio.3001007 <https://doi.org/10.1371/journal.pbio.3001007>`_.

The documentation covers ClipKIT |release|. Report the version you used.
`Download citation metadata (CFF) <https://jlsteenwyk.com/ClipKIT/CITATION.cff>`__
or :doc:`compare related tools and their papers <other_software/index>`.

.. toctree::
   :caption: Get started
   :hidden:

   getting_started/index

.. toctree::
   :caption: Use ClipKIT
   :hidden:

   Trimming modes and options <advanced/index>
   Performance assessment <performance_assessment/index>
   Frequently asked questions <frequently_asked_questions/index>

.. toctree::
   :caption: Project
   :hidden:

   about/index
   Release notes <change_log/index>
   Compare tools <other_software/index>

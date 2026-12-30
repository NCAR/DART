.. _xmodel:

Multi-model DART (xmodel)
=========================

The ``models/xmodel`` directory contains everything you need to compile
multiple model_mod files into a single DART executable.

.. toctree::
   :maxdepth: 1

   xmodel-quickstart
   xmodel-reference
   xmodel-example-workflow
   xmodel-implementation-summary

Start here
----------

- **New users**: start with :ref:`xmodel-quickstart`, a 5-step guide to get
  running quickly.
- **Detailed information**: see :ref:`xmodel-reference`, comprehensive
  documentation with examples and troubleshooting.
- **Complete example**: see :ref:`xmodel-example-workflow`, a step-by-step
  walkthrough of building with cam-fv and wrf.
- **Implementation details**: see :ref:`xmodel-implementation-summary`, a
  technical summary of the design and implementation.

Key features
------------

- **Auto-generated multi-model wrapper**: no manual editing required.
- **Automatic domain tracking**: monitors which domains belong to which model.
- **QTY-based observation routing**: configure which model handles which
  observations.
- **Multi-domain file I/O**: each model writes its own files correctly.
- **Flexible configuration**: easy to add or remove models.
- **Build verification**: catch configuration errors before building.

Quick links
-----------

Getting started
~~~~~~~~~~~~~~~

- :ref:`Quick start (5 steps) <xmodel-quickstart-steps>`
- :ref:`Changing which models to include <xmodel-changing-models>`
- :ref:`Common use cases <xmodel-common-use-cases>`

Configuration
~~~~~~~~~~~~~

- :ref:`Model selection <xmodel-configuration-details>`
- :ref:`Model short names <xmodel-model-short-names>`
- :ref:`Observation quantity routing <xmodel-obs-qty-routing>`
- :ref:`Location module <xmodel-location-module>`
- :ref:`Extra dependencies <xmodel-extra-dependencies>`

Building
~~~~~~~~

- :ref:`Basic build <xmodel-quickstart-steps>`
- :ref:`Build with different models <xmodel-changing-configuration>`
- :ref:`Clean and rebuild <xmodel-clean-rebuild>`

Adding models
~~~~~~~~~~~~~

- :ref:`How to add a new model <xmodel-adding-a-new-model>`

Troubleshooting
~~~~~~~~~~~~~~~

- :ref:`Common problems and solutions <xmodel-quickstart-troubleshooting>`
- :ref:`Troubleshooting workflow <xmodel-troubleshooting-workflow>`

Implementation
~~~~~~~~~~~~~~

- :ref:`Design pattern <xmodel-design-pattern>`
- :ref:`How it works <xmodel-how-it-works>`
- :ref:`File structure <xmodel-file-structure>`
- :ref:`Current limitations <xmodel-current-limitations>`

Essential commands
------------------

.. code-block:: bash

   # Show current configuration
   ./show_config.sh

   # Verify setup before building
   ./verify_setup.sh

   # Build all executables
   ./quickbuild.sh

   # Clean build artifacts
   ./quickbuild.sh clean

   # Build without MPI
   ./quickbuild.sh nompi

   # Build single program
   ./quickbuild.sh filter

Configuration file
------------------

- ``model_config.sh``: the main configuration file (edit this to select models).

Generated files
---------------

During the build, the following are created in ``work/``:

- ``preprocessed/``: directory containing renamed model_mod files
- ``assim_model_mod.f90``: auto-generated multi-model wrapper
- executables: built DART programs (filter, perfect_model_obs, etc.)

Utility scripts
---------------

.. list-table::
   :header-rows: 1

   * - Script
     - Purpose
     - When to use
   * - ``quickbuild.sh``
     - Build executables
     - Ready to build
   * - ``verify_setup.sh``
     - Test configuration
     - Before building
   * - ``show_config.sh``
     - Display config
     - Check current settings
   * - ``model_config.sh``
     - Configure models
     - Changing which models to include
   * - ``generate_assim_model_mod.sh``
     - Auto-generate wrapper
     - Called automatically by quickbuild
   * - ``preprocess_model_mod.sh``
     - Rename model_mod
     - Called automatically by quickbuild

Typical workflow
----------------

#. **Configure**: edit ``model_config.sh`` to select models.
#. **Verify**: run ``./verify_setup.sh`` to test the configuration.
#. **Build**: run ``./quickbuild.sh`` to compile executables.
#. **Test**: run ``./model_mod_check`` to verify initialization.
#. **Use**: run DART programs (filter, perfect_model_obs, etc.).

Examples by use case
--------------------

- *I want to build with the default models (cam-fv + wrf)*: see
  :ref:`xmodel-quickstart-steps`.
- *I want to use different models*: see :ref:`xmodel-changing-models`.
- *I want to add a new model*: see :ref:`xmodel-adding-a-new-model`.
- *I'm getting build errors*: see :ref:`xmodel-quickstart-troubleshooting`.
- *I want to understand how it works*: see :ref:`xmodel-design-pattern`.
- *I want a complete step-by-step example*: see :ref:`xmodel-example-workflow`.

Getting help
------------

#. **Check the documentation**: most questions are answered in one of these pages.
#. **Run verify_setup.sh**: catches most configuration issues.
#. **Review error messages**: they often point to the specific problem.
#. **Check the examples**: see working configurations.

Design philosophy
-----------------

The multi-model system is designed to be:

- **Flexible**: support any number of models, not just 2.
- **Declarative**: specify models in configuration, not hard-coded.
- **Modular**: each model is preprocessed independently.
- **Extensible**: easy to add new models without changing existing code.
- **Verifiable**: test the configuration before building.

Contributing
------------

When adding new models or features:

#. Update ``model_config.sh`` with model mappings.
#. Update ``generate_assim_model_mod.sh`` if model-specific code is needed in
   the generated ``assim_model_mod.f90``.
#. Test with ``verify_setup.sh``.
#. Document any special requirements in :ref:`xmodel-reference`.

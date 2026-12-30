.. _xmodel-quickstart:

Multi-model DART quick start
============================

What is this?
-------------

The ``models/xmodel`` directory provides infrastructure for compiling multiple
DART model_mod files into a single executable. This enables multi-model data
assimilation scenarios.

.. _xmodel-quickstart-steps:

Quick start (5 steps)
---------------------

1. Navigate to the xmodel work directory
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   cd $DART/models/xmodel/work

2. Review the configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Open ``model_config.sh`` and check:

**Which models to include:**

.. code-block:: bash

   # Default configuration
   MODELS=(cam-fv wrf)

**How quantities are routed:**

.. code-block:: bash

   # Default model for unmapped observation quantities
   DEFAULT_INTERPOLATE_MODEL="camfv"

   # Which quantities each model handles
   MODEL_QTYS["camfv"]="QTY_TEMPERATURE QTY_U_WIND_COMPONENT ..."
   MODEL_QTYS["wrf"]="QTY_VERTICAL_VELOCITY ..."

You can view the full configuration with:

.. code-block:: bash

   ./show_config.sh

3. Verify the setup
~~~~~~~~~~~~~~~~~~~

Run the verification script to test your configuration:

.. code-block:: bash

   ./verify_setup.sh

This will:

- Validate your configuration
- Test preprocessing of model_mod files
- Show you what will be built
- Help catch configuration errors before building

4. Build the executables
~~~~~~~~~~~~~~~~~~~~~~~~

If verification passed:

.. code-block:: bash

   ./quickbuild.sh

This will:

- Preprocess each model's ``model_mod.f90`` with model-specific prefixes
- Generate preprocessor flags
- Compile all sources
- Build executables (filter, perfect_model_obs, model_mod_check)

5. Check the results
~~~~~~~~~~~~~~~~~~~~

After building, you should have:

.. code-block:: bash

   ls -1 filter model_mod_check perfect_model_obs
   filter
   model_mod_check
   perfect_model_obs

.. _xmodel-changing-models:

Changing which models to include
--------------------------------

Edit the ``MODELS`` array in ``model_config.sh``:

.. code-block:: bash

   # Two models
   MODELS=(cam-fv wrf)

   # Three models
   MODELS=(cam-fv wrf ROMS_rutgers)

   # Different models
   MODELS=(lorenz_96 lorenz_63)

Configuring observation routing
-------------------------------

The system routes observations to models based on observation quantity (QTY).
Configure this in ``model_config.sh``:

.. code-block:: bash

   # Default model for any unmapped quantities
   DEFAULT_INTERPOLATE_MODEL="camfv"

   # Assign specific quantities to each model
   declare -A MODEL_QTYS

   # Atmospheric model handles atmospheric quantities
   MODEL_QTYS["camfv"]="QTY_TEMPERATURE QTY_U_WIND_COMPONENT QTY_V_WIND_COMPONENT QTY_SURFACE_PRESSURE"

   # WRF handles hydrometeor quantities
   MODEL_QTYS["wrf"]="QTY_RAINWATER_MIXING_RATIO QTY_GRAUPEL_MIXING_RATIO"

**Key points:**

- QTY names must match those in ``obs_kind_mod.f90``.
- Quantities not explicitly mapped use the default model.
- The system prints the routing table during initialization.

.. _xmodel-common-use-cases:

Common use cases
----------------

Case 1: atmospheric models only
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # In model_config.sh
   MODELS=(cam-fv wrf)
   LOCATION=threed_sphere

Case 2: 1D toy models
~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # In model_config.sh
   MODELS=(lorenz_96 lorenz_63)
   LOCATION=oned

Case 3: coupled system
~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # In model_config.sh
   MODELS=(cam-fv MOM6)  # Atmosphere + Ocean
   LOCATION=threed_sphere

.. _xmodel-quickstart-troubleshooting:

Troubleshooting
---------------

Error: "No short name mapping for model"
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Problem**: you specified a model in ``MODELS`` that doesn't have a short name
defined.

**Solution**: add it to ``MODEL_SHORT_NAMES`` in ``model_config.sh``:

.. code-block:: bash

   MODEL_SHORT_NAMES["mymodel"]="mymod"

Error: "model_mod.f90 not found"
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Problem**: the model directory doesn't exist or doesn't have a ``model_mod.f90``.

**Solution**:

#. Check the model name matches the directory: ``ls $DART/models/``
#. Verify ``model_mod.f90`` exists: ``ls $DART/models/mymodel/model_mod.f90``

Error: location module incompatibility
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Problem**: models use different location modules.

**Solution**: all models in a multi-model build must use the same location
module. Check each model's requirements and choose compatible models.

Build fails with compilation errors
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Problem**: could be various issues.

**Solutions**:

#. Run ``./verify_setup.sh`` first to catch configuration issues.
#. Check the ``preprocessed/`` directory has renamed model_mod files.
#. Review error messages for missing files or undefined symbols.

Understanding the build process
-------------------------------

Step 1: preprocessing
~~~~~~~~~~~~~~~~~~~~~

For each model in ``MODELS``, the build script:

#. Takes the original ``model_mod.f90`` from ``$DART/models/MODEL/``
#. Renames the module: ``model_mod`` → ``{short_name}_model_mod``
#. Renames all public functions: ``function`` → ``{short_name}_function``
#. Saves the result to ``work/preprocessed/{short_name}_model_mod.f90``

Example:

.. code-block:: fortran

   ! Original cam-fv/model_mod.f90
   module model_mod
     subroutine static_init_model()

   ! Preprocessed camfv_model_mod.f90
   module camfv_model_mod
     subroutine camfv_static_init_model()

Step 2: generating the wrapper
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The multi-model ``assim_model_mod.f90`` is generated from the configured models. It:

- Tracks state vector indices for each model
- Routes function calls to the appropriate model_mod

Step 3: compilation and linking
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

All sources are compiled and linked together into the final executables.

Next steps
----------

Testing your build
~~~~~~~~~~~~~~~~~~

#. **Run model_mod_check**:

   .. code-block:: bash

      ./model_mod_check

   This should initialize all models and report their sizes.

#. **Check preprocess output**:

   .. code-block:: bash

      ./preprocess

   This should list observation types from all models.

#. **Examine the state vector**: check that the combined state includes all models.

Implementing full functionality
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The current implementation has some stub functions that need to be completed
based on your specific multi-model requirements:

- **Model advance** (``adv_1step``)
- **Perturbations** (``pert_model_copies``)
- **Localization** (``get_close_obs``, ``get_close_state``)
- **Vertical conversion** (``convert_vertical_obs``, ``convert_vertical_state``)

See :ref:`xmodel-current-limitations` for details.

Examples
--------

Example 1: build with default models (cam-fv + wrf)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   cd $DART/models/xmodel/work
   ./verify_setup.sh    # Check configuration
   ./quickbuild.sh      # Build everything

Example 2: build with Lorenz models
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   cd $DART/models/xmodel/work

   # Edit model_config.sh:
   #   MODELS=(lorenz_96 lorenz_63)
   #   LOCATION=oned

   ./verify_setup.sh
   ./quickbuild.sh

Example 3: add a new model
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # 1. Edit model_config.sh to add the model:
   #    MODELS=(cam-fv wrf my-new-model)
   #    MODEL_SHORT_NAMES["my-new-model"]="mynew"

   # 2. Verify and build (assim_model_mod.f90 is generated automatically):
   ./verify_setup.sh
   ./quickbuild.sh

See :ref:`xmodel-adding-a-new-model` for details.

Getting help
------------

- **Check** :ref:`xmodel-reference` for detailed documentation.
- **Run verify_setup.sh** to diagnose configuration issues.
- **Examine the preprocessed/ directory** to see renamed files.
- **Review build output** for specific error messages.

File reference
--------------

.. code-block:: text

   models/xmodel/
   └── work/
       ├── quickbuild.sh               # Main build script
       ├── model_config.sh             # Configuration (edit this!)
       ├── generate_assim_model_mod.sh # Generates assim_model_mod.f90
       ├── preprocess_model_mod.sh     # Preprocessing script
       ├── verify_setup.sh             # Verification script
       ├── show_config.sh              # Display current configuration
       ├── assim_model_mod.f90         # Multi-model wrapper (generated during build)
       └── preprocessed/               # Generated files (created during build)

Tips
----

#. **Always run verify_setup.sh first**: it catches most issues before building.
#. **Start simple**: test with 1 or 2 models before adding more.
#. **Check compatibility**: ensure models use the same location module.
#. **Clean between builds**: run ``./quickbuild.sh clean`` if you change the configuration.
#. **Examine preprocessed files**: this helps you understand what the scripts are doing.

Philosophy
----------

The multi-model system is designed to be:

- **Flexible**: not limited to 1 or 2 models; include as many as needed.
- **Declarative**: specify models in configuration, not hard-coded.
- **Modular**: each model_mod is preprocessed independently.
- **Extensible**: easy to add new models without changing existing code.

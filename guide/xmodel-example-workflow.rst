.. _xmodel-example-workflow:

Multi-model DART example workflow
=================================

This page walks through a complete example of setting up and building a
multi-model DART executable with cam-fv and wrf.

Initial setup
-------------

Step 1: navigate to the xmodel directory
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   cd $DART/models/xmodel/work

Step 2: check the current configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./show_config.sh

Expected output:

.. code-block:: text

   =========================================
   Multi-Model Build Configuration Summary
   =========================================

   Models to include (2):
     - cam-fv (short name: camfv)
       Extras: /path/to/DART/models/cam-common-code
     - wrf (short name: wrf)
       Excludes: experiments

   Location module: threed_sphere

   Observation quantity routing:
     Default interpolate model: camfv

     Model-specific quantities:
       camfv:
         - QTY_TEMPERATURE
         - QTY_U_WIND_COMPONENT
         - QTY_V_WIND_COMPONENT
         - QTY_SURFACE_PRESSURE
         - QTY_SPECIFIC_HUMIDITY
         - QTY_PRESSURE
       wrf:
         - QTY_VERTICAL_VELOCITY
         - QTY_RAINWATER_MIXING_RATIO
         - QTY_GRAUPEL_MIXING_RATIO

   =========================================

Verification phase
------------------

Step 3: verify the setup
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./verify_setup.sh

This will:

#. Validate the configuration
#. Test preprocessing of each ``model_mod.f90``
#. Check that renamed modules are created correctly

Expected output (abbreviated):

.. code-block:: text

   =========================================
   Multi-Model Setup Verification
   =========================================

   Validating configuration...
   Configuration is valid!

   Testing model_mod preprocessing...

   Processing: cam-fv -> camfv_model_mod.f90
     ✓ Preprocessing successful
     ✓ Output file created
     ✓ Module renamed correctly
     ✓ Functions appear to be renamed

   Processing: wrf -> wrf_model_mod.f90
     ✓ Preprocessing successful
     ✓ Output file created
     ✓ Module renamed correctly
     ✓ Functions appear to be renamed

   =========================================
   ✓ All tests passed!

   Your multi-model setup appears to be configured correctly.
   You can now run: ./quickbuild.sh
   =========================================

Step 4: examine preprocessed files (optional)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ls -l preprocessed_test/
   head -50 preprocessed_test/camfv_model_mod.f90

This lets you see exactly how the preprocessing renamed the modules and
functions.

Build phase
-----------

Step 5: run the build
~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./quickbuild.sh

The build process will:

#. **Display the configuration**

   .. code-block:: text

      ================================================
      Multi-Model DART Build Configuration
      ================================================
      Models to include: cam-fv wrf
      Location module: threed_sphere
      Work directory: /path/to/work
      Preprocessed files: /path/to/work/preprocessed
      ================================================

#. **Preprocess each model**

   .. code-block:: text

      Preprocessing cam-fv model_mod.f90 -> camfv_model_mod.f90
      Preprocessing complete!
      Module renamed to: camfv_model_mod
      All public routines prefixed with: camfv_

      Preprocessing wrf model_mod.f90 -> wrf_model_mod.f90
      Preprocessing complete!
      Module renamed to: wrf_model_mod
      All public routines prefixed with: wrf_

#. **Build preprocess**

   .. code-block:: text

      Building preprocess...

#. **Compile and link**

   .. code-block:: text

      Building DART executables with multiple models...
      [compilation output...]

#. **Report completion**

   .. code-block:: text

      ================================================
      Multi-model build complete!
      ================================================
      Models included: cam-fv wrf

      To change which models are included, edit the
      MODELS array at the top of this script.
      ================================================

Step 6: verify the build succeeded
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ls -lh filter model_mod_check perfect_model_obs

Expected output:

.. code-block:: text

   -rwxr-xr-x  1 user  group  2.1M Feb 25 10:30 filter
   -rwxr-xr-x  1 user  group  1.8M Feb 25 10:30 model_mod_check
   -rwxr-xr-x  1 user  group  1.9M Feb 25 10:30 perfect_model_obs

Testing phase
-------------

Step 7: test model initialization
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``input.nml`` needs to be created with appropriate namelist settings for both
models. For example:

.. code-block:: fortran

   &wrf_model_nml
   ...
   /

   &camfv_model_nml
   ...
   /

   &model_mod_check_nml
     input_state_files     = 'caminput.nc', 'wrfinput_d01'
     output_state_files    = 'mmc_output1.nc', 'mmc_output2.nc'
   /

.. code-block:: bash

   ./model_mod_check

.. _xmodel-changing-configuration:

Changing configuration
----------------------

Example: switch to different models
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Edit ``model_config.sh``:

.. code-block:: bash

   # Change the MODELS array:
   MODELS=(cam-fv wrf)

   # Also update LOCATION if needed:
   LOCATION=threed_sphere

   # And the observation quantity routing if needed:
   DEFAULT_INTERPOLATE_MODEL="camfv"
   MODEL_QTYS["camfv"]=...
   MODEL_QTYS["wrf"]=...

Verify the new configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./show_config.sh
   ./verify_setup.sh

.. _xmodel-clean-rebuild:

Clean and rebuild
~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ./quickbuild.sh clean
   ./quickbuild.sh

.. _xmodel-troubleshooting-workflow:

Troubleshooting workflow
------------------------

If verify_setup.sh fails
~~~~~~~~~~~~~~~~~~~~~~~~

#. **Read the error messages carefully.**
#. **Check model names match directories**:

   .. code-block:: bash

      ls $DART/models/

#. **Verify short names are defined**:

   .. code-block:: bash

      grep "MODEL_SHORT_NAMES" model_config.sh

#. **Check model_mod.f90 exists**:

   .. code-block:: bash

      ls $DART/models/cam-fv/model_mod.f90
      ls $DART/models/wrf/model_mod.f90

If quickbuild.sh fails
~~~~~~~~~~~~~~~~~~~~~~

#. **Run verify_setup.sh first.**
#. **Clean and retry**:

   .. code-block:: bash

      ./quickbuild.sh clean
      ./quickbuild.sh

#. **Check preprocessed files were created**:

   .. code-block:: bash

      ls preprocessed/

#. **Review compilation errors** for specific issues.

File locations after build
--------------------------

.. code-block:: text

   work/
   ├── assim_model_mod.f90           # Generated during build
   ├── preprocessed/                 # Preprocessed model_mod files
   │   ├── camfv_model_mod.f90
   │   └── wrf_model_mod.f90
   ├── filter
   ├── model_mod_check
   ├── perfect_model_obs
   └── ... (and others if added to quickbuild.sh)

Next steps
----------

After successfully building:

#. **Create namelists** for your multi-model experiment.
#. **Prepare initial conditions** for each model.
#. **Set up observations** compatible with both models.
#. **Run filter** or other DART programs.
#. **Analyze results** from multi-model assimilation.

Summary
-------

The complete workflow is:

.. code-block:: bash

   cd $DART/models/xmodel/work
   ./show_config.sh              # Check what's configured
   ./verify_setup.sh             # Verify before building
   ./quickbuild.sh               # Build everything
   ./model_mod_check             # Test the build

   # To rebuild with different models:
   # 1. Edit model_config.sh
   # 2. Repeat the above steps

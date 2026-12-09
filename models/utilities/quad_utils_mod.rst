.. _quad_utils_mod:

======================
quad_utils_mod
======================

.. contents:: 
   :depth: 3
   :local:

Overview
--------

The ``quad_utils_mod`` module provides horizontal interpolation utilities for
longitude–latitude grids that are logically rectangular. It supports regular,
irregularly spaced, and fully curvilinear grids. Various forward operators use this 
interpolation routine to map between observation locations and model state variables.

The module implements both grid search and interpolation capabilities.

Supported Grid Types
--------------------

The module supports three grid types:

``GRID_QUAD_FULLY_REGULAR``
   A regular latitude–longitude grid with uniform spacing. Grid coordinates are
   defined analytically using starting values and constant increments. Example: 

.. code-block:: text

   lat ↑
        (0,2) --- (1,2) --- (2,2)
          |        |        |
        (0,1) --- (1,1) --- (2,1)
          |        |        |
        (0,0) --- (1,0) --- (2,0)
                        → lon

``GRID_QUAD_IRREG_SPACED_REGULAR``
   A logically rectangular grid with non-uniform spacing in longitude and/or
   latitude. Coordinates are defined using 1D arrays. Example: 

.. code-block:: text

   lat ↑
        (0,2) ---- (1.5,2) ------ (3,2)
          |          |            |
        (0,1) ---- (1.5,1) ------ (3,1)
          |          |            |
        (0,0) ---- (1.5,0) ------ (3,0)
                             → lon

``GRID_QUAD_FULLY_IRREGULAR``
   A curvilinear grid defined by 2D longitude and latitude arrays. Grid cells are
   general quadrilaterals and may be distorted. This type is used for dipole and 
   tripole grids. Example: 

.. code-block:: text

   lat ↑
            o--------o-------o
           /        /       /
          /        /       /
         o--------o-------o
         |      / |     /
         |    /   |   /
         o------o---o
                          → lon

All grid types are assumed to be logically rectangular.

General Workflow
----------------

Before using the interpolation utilities, the user must first identify the
structure of the model grid. In particular, determine whether the grid is:

- fully regular (uniform spacing),
- logically rectangular with non-uniform spacing, or
- fully irregular (curvilinear, defined by 2D coordinate arrays).

This classification determines how the interpolation handle is initialized and
how grid coordinates are provided.

The typical usage pattern is:

1. Initialize an interpolation handle using ``init_quad_interp`` with the
   appropriate grid type.
2. Provide grid coordinate information using one of the ``set_*`` routines
   corresponding to the grid type.
3. Locate the grid cell containing a given longitude/latitude using
   ``quad_lon_lat_locate``.
4. Interpolate values using ``quad_lon_lat_evaluate``.
5. Finalize and deallocate resources using ``finalize_quad_interp``.

Interpolation Methods
---------------------

Regular and Irregularly Spaced Grids
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For regular and semi-regular grids, interpolation is performed using standard
bilinear interpolation in index space. The method:

- identifies the bounding grid indices,
- computes fractional distances in longitude and latitude, and 
- performs sequential linear interpolation.

Fully Irregular Grids
^^^^^^^^^^^^^^^^^^^^^

For fully irregular grids, interpolation is performed in physical space using
the four corners of the enclosing quadrilateral. Two methods are available,
selected per handle with the optional ``interp_method`` argument to
``init_quad_interp``:

``QUAD_INTERP_BILINEAR`` (default)
   Bilinear interpolation in longitude–latitude space, described below.

``QUAD_INTERP_IDW``
   Inverse distance weighting. Each corner is weighted by one over the square
   of its great-circle distance to the location. If the location is within
   about 1 mm (1.56e-11 radians) of a corner, that corner's value is used. The
   result is kept within the range of the four corner values. The distances
   are the same as the ``threed_sphere`` ``location_mod`` ``get_dist`` gives
   (with ``approximate_distance = .false.``), but are computed inside
   ``quad_utils_mod``, so the module does not depend on a location module.

.. code-block:: fortran

   call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CENTERS, &
                         global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                         interp_handle=h, interp_method=QUAD_INTERP_IDW)

Bilinear Interpolation
""""""""""""""""""""""

The interpolant is assumed a surface, defined as:

.. math::

   f(x, y) = a + b x + c y + d x y

The coefficients are determined from the values at the four corners of the
quadrilateral by solving a local 3x3 linear system. This system is solved 
using Gaussian elimination with partial pivoting.

An optional rotation of the quadrilateral can be applied prior to interpolation
to improve numerical behavior.

Search Algorithm
""""""""""""""""

For fully irregular grids, a two-stage search is used to efficiently locate the
containing quadrilateral:

1. A coarse regular latitude–longitude grid is constructed.
2. Each coarse grid cell stores a list of overlapping quadrilaterals.
3. At runtime, only the subset of candidate quadrilaterals associated with the
   relevant coarse cell is searched.

This significantly reduces the computational cost compared to a global search.

Interpolation Options
---------------------

The interpolation handle supports several configuration options:

``global_grid``
   Indicates that the grid is global. Enables cyclic longitude and pole wrapping.

``spans_lon_zero``
   Indicates that the grid crosses the 0/360 longitude discontinuity.

``pole_wrap``
   Enables wrapping across the poles.

``north_to_south`` 
   Indicates latitude ordering.

``grid_staggering``
   Specifies the location of grid points relative to the cell (center, edges,
   or corners).

``interp_method`` (optional, fully irregular grids only)
   ``QUAD_INTERP_BILINEAR`` (default) or ``QUAD_INTERP_IDW``.

``exclude_pole_quads`` (optional, fully irregular grids only)
   If ``.true.``, quadrilaterals that contain or touch a geographic pole are
   left out of the search. See `Pole Handling`_. Default ``.false.``.

These options influence both search and interpolation behavior.

Special Considerations
----------------------

Dipole and Tripole Grids
^^^^^^^^^^^^^^^^^^^^^^^^

Dipole and tripole grids are treated as fully irregular grids. No special
interpolation algorithm is used for these grids; instead, they are handled
through the general quadrilateral interpolation framework.

Mask Handling
^^^^^^^^^^^^^

An optional mask can be provided for fully irregular grids. If any of the four
corners of a quadrilateral cell are masked, interpolation within that cell is
not performed. Note the polarity: ``mask(i,j) = .true.`` means the point is
**invalid** (for example land), not that it is valid.

Pole Handling
^^^^^^^^^^^^^

On a fully irregular global grid (for example a dipole grid with the
geographic North Pole in the ocean) some quadrilaterals contain a pole, have
a side that passes over a pole, or have a corner at a pole. The longitude–latitude search and the bilinear
interpolation do not work in these quadrilaterals.

A quadrilateral is classified as a pole quadrilateral if:

- a corner is at a pole (latitude within 1.0e-4 degrees of ±90). The longitude
  of a grid point at a pole has no meaning, so the longitude tests below cannot
  be used for that quadrilateral.
- the longitude winds through a full turn going around its corners (a pole is
  inside it), or
- two adjacent corners are 180 degrees apart in longitude (a pole is on that
  side).

With ``exclude_pole_quads = .true.`` these quadrilaterals are left out of the
search. If a location is not in any other quadrilateral, it is tested against
the pole quadrilaterals, using a polar stereographic projection, and
``quad_lon_lat_locate`` returns:

- ``QUAD_STATUS_POLE_INTERIOR`` (5) if the pole is inside the quadrilateral, or
- ``QUAD_STATUS_POLE_EDGE`` (4) if the pole is on a side or at a corner.

The pole information is stored in each interpolation handle, so several
handles (for example T and U grids) can be used at the same time.

Return Codes
^^^^^^^^^^^^

For fully irregular grids, ``quad_lon_lat_locate`` returns:

== ==========================================================================
0  success
1  the location is not inside any valid quadrilateral
2  no neighboring grid index (edge of a regional grid)
4  the location is inside a quadrilateral with a pole on a side or corner
5  the location is inside a quadrilateral that contains a pole
== ==========================================================================

Limitations
-----------

- Only logically rectangular grids are supported.
- Fully unstructured meshes are not supported.
- Fully irregular grids require storage of 2D longitude and latitude arrays,
  which may increase memory usage for very high-resolution grids.
- Mask handling is conservative; partial-cell interpolation is not supported.
- Bilinear interpolation in highly distorted or nearly degenerate
  quadrilaterals may fail due to ill-conditioning of the local system.
- Locations inside pole quadrilaterals are not interpolated.

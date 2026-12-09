=====================
Reading an Image File
=====================

:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.from_file` makes one
:class:`~oops.observation.Snapshot` from one LORRI image. It accepts either file of the
product, the FITS file or its PDS3 label:

.. code-block:: python

   from host_new_horizons import NewHorizonsLORRI

   snapshot = NewHorizonsLORRI.from_file(
       'NHJULO_2001/data/20070110_003071/lor_0030713591_0x633_sci.fit')
   snapshot = NewHorizonsLORRI.from_file(
       'NHJULO_2001/data/20070110_003071/lor_0030713591_0x633_sci.lbl')

What is read
============

A path that ends in ``.fit`` or ``.fits``, in any case, is read as a FITS file. A path
that ends in ``.lbl``, in any case, is read as a PDS3 label, and so is any other file
whose first bytes hold ``PDS_VERSION_ID``. Any other file raises
:exc:`~oops.host.WrongHostError`. What the host reads depends on the file it is given
and on the ``astrometry`` option. An astrometry read is for work that needs only the
image's time and geometry, so it leaves the image arrays unread.

.. list-table::
   :header-rows: 1

   * - Input
     - Normal read
     - With ``astrometry=True``
   * - FITS file
     - The FITS file alone: its headers and its arrays.
     - The FITS file's headers alone.
   * - PDS3 label
     - The label, and the whole FITS file beside it.
     - The label alone. The FITS file need not exist.

The metadata come from whatever was read, as :doc:`user_guide_metadata` describes. The
``data`` subfield, and the ``error`` and ``quality`` subfields of a calibrated image,
hold the image arrays except in an astrometry read.

An astrometry read of a PDS3 label reads the label alone, without the FITS header. It
accepts only the default ``geom`` and ``pointing`` options, which take the position and
the pointing from the SPICE kernels, and it has no calibration.

Finding the FITS file
=====================

Given a PDS3 label, the host reads the FITS file that the label's ``^IMAGE`` pointer
names, in the label's directory. The labels write that name in upper case, such as
``LOR_0030713591_0X633_SCI.FIT``, while the archive stores each file in the same case as
its label, which is lower case. The host therefore writes the name in the case of the
label's own name: in lower case if the label's name is all lower case, in upper case if
it is all upper case, and as the pointer writes it otherwise.

The file subfields name the FITS file, also when the input is the label:

``filepath`` and ``basename``
    The path of the FITS file and its name.

``image_url``
    The absolute path or URL of the FITS file.

``image_abspath``
    The path of the FITS file on the local disk: the file itself if it is local, or the
    copy that the read downloaded into the local cache if it is remote. It is present
    whenever the read opened the FITS file, which an astrometry read of a label does
    not.

``label_url`` and ``label_abspath``
    The absolute path or URL of the PDS3 label and its path on the local disk, present
    only when the input is the label.

Options
=======

These options are particular to the New Horizons host:

``geom``
    ``"spice"``, the default, takes the spacecraft's position from the SPICE ephemerides.
    ``"fits"`` takes it from the FITS header, as a path in a straight line about the Sun
    through the position and velocity that the header gives at the middle of the
    exposure.

``pointing``
    ``"spice"``, the default, takes the pointing from the C kernels (see
    :doc:`user_guide_geometry`). ``"fits"`` takes it from the FITS header's world
    coordinates and north clock angle. ``"fitsapp"`` treats the header's pointing as
    apparent, corrected for aberration, rather than geometric. ``"fits90"`` uses the
    header's pointing and adds 90° to the north clock angle of an image taken before
    2013, which corrects an error in the first archive delivery.

``fov_type``
    ``"fast"``, ``"slow"``, or ``"flat"``, as :doc:`user_guide_products` describes.

``pds3_options``
    Options for the PDS3 label parser. The host parses every label with the parser's
    strict method unless these options give another. The strict
    method parses a LORRI label as it is written. The host always parses a label with
    ``sources=True``, because it gives each time as the text that the label writes,
    but the ``_source`` keys that this option adds appear in the metadata only if these
    options give ``sources=True``, as those that OOPS passes do.

    Two cases are not supported. A set or sequence of times written with spaces
    instead of commas, which only the loose method accepts, makes the read fail.
    And a :class:`~pdsparser.Pds3Label` given without its source text is parsed
    again with these options, so one parsed with other options, such as
    ``first_suffix=False`` for a label that repeats a time keyword, can fail too.

``select``
    Chooses among the observations of the file, which holds one. None, the default, and
    0 return that observation, and a slice returns a tuple of it. A name, or a tuple of
    indexes, slices, and names, is accepted as :meth:`oops.host.Host.from_file` accepts
    one, but the host gives its observation no name, so a name raises
    :exc:`~oops.OopsValueError`.

``astrometry``
    True for an astrometry read, as described above.

The standard OOPS overrides, ``target``, ``lightsource``, ``path``, ``frame``,
``cadence``, ``fov``, ``calibrations``, ``timeshift``, ``navigation``, ``tracker``, and
``parallel``, replace what the host would otherwise build. They are listed with
:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.from_file`. A ``frame`` override,
such as a :class:`~oops.frame.Cmatrix`, is used as it is given. ``tracker`` and
``parallel`` cannot both be given.

To start from a pointing offset in pixels, *(du, dv)*, convert it to angles with the
field of view and pass it as ``navigation``:

.. code-block:: python

   from host_new_horizons import NewHorizonsLORRI

   path = 'NHJULO_2001/data/20070110_003071/lor_0030713591_0x633_sci.fit'
   (du, dv) = (3.5, -2.0)      # the offset in pixels

   obs = NewHorizonsLORRI.from_file(path, astrometry=True)
   obs = NewHorizonsLORRI.from_file(
       path, navigation=obs.fov.offset_angles_from_duv((du, dv)))

Any other keyword raises :exc:`TypeError`, so that a misspelled argument is not
silently ignored.

Reading a file through oops.Host
================================

:meth:`oops.host.Host.from_file` recognizes a LORRI image from its PDS3 label or its
FITS header and passes it, with every other argument, to
:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.from_file`. A label or a FITS file
is passed as its path, and the host reads it itself, with the strict method for a label,
so the two calls read the same files.

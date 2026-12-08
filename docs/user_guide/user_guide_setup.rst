=====
Setup
=====

Installation
============

The package needs Python 3.11 or later and installs from PyPI:

.. code-block:: sh

   pip install rms-host-new-horizons

It brings in OOPS (``rms-oops``) and the readers that the host uses for PDS3 labels,
FITS files, and PDS3 index tables.

SPICE kernels
=============

The geometry of every image comes from the New Horizons SPICE kernels. The host reads
them through ``spicedb``, which is distributed with OOPS and finds them with two
environment variables:

``SPICE_PATH``
    The directory that holds the kernels, as a local path or a URL. If it is not set,
    ``$OOPS_RESOURCES/SPICE`` is used.

``SPICE_SQLITE_DB_NAME``
    The SQLite database that lists the kernels. If it is not set, ``SPICE.db`` in the
    ``SPICE_PATH`` directory is used.

The kernels and the database are the ones that OOPS itself uses. The
`rms-oops README <https://github.com/SETI/rms-oops#environment-variables>`_ describes
these variables and the ``SPICE`` directory of ``$OOPS_RESOURCES`` that holds them.

The host selects all of its kernels from the database, once, for the whole mission from
the launch on 2006 January 19 through 2021: the leap-second kernel, the planetary
constants of the Jupiter and Pluto systems, and the spacecraft's clock, frame, and
instrument kernels, its ephemerides, and its C kernels. A metakernel can be furnished in
their place (see below). Importing the package loads no kernels.

The spacecraft clock kernel converts the spacecraft's clock counts to times. The host
loads the newest one that the database lists. With
``New-Horizons/SCLK/new_horizons_3381.tsc``, each image's clock count gives the start
time of its FITS header to 0.0001 ms.

The ephemerides give the position of the spacecraft. The host loads its predicted
ephemerides, the kernel sets named ``NH-SPK-PREDICTED``, and then its reconstructed
ones, named ``NH-SPK-RECONSTRUCTED``, so that a reconstructed ephemeris takes precedence
over a predicted one for the times it covers. The reconstructed ephemerides cover the
launch through 2019 February 14, the last of them being
``New-Horizons/SPK-reconstructed/nh_recon_arrokoth_od147_v01.bsp``, and the predicted
ephemeris ``New-Horizons/SPK-predicted/nh_pred_alleph_od164.bsp`` covers the time from
2019 January 1 on. Some of these files also give the positions of bodies near the
spacecraft, such as Jupiter's moons, Pluto's moons, and Arrokoth, and for the times they
cover these take precedence over the planetary ephemerides.

The predicted ephemeris ``nh_pred_alleph_od164.bsp`` also gives the Sun and the
barycenters of the planets from 1993 to 2050. Because the host loads it after the
planetary ephemerides, it replaces them for the Sun and the barycenters over that whole
span, at every time of the mission. The direction of a target from the spacecraft does not
change, but a position relative to the Sun or to a barycenter does: Pluto's position
from the Sun differs by about 1,000 km at the flyby.

The C kernels give the pointing of the spacecraft. The host loads every C kernel of the
spacecraft that the database lists. The kernel set ``NH-CK-RECONSTRUCTED`` gives the
pointing through 2021, one file a year from
``New-Horizons/CK-reconstructed/merged_nhpc_2006_v001.bc`` through
``New-Horizons/CK-reconstructed/merged_nhpc_2021_v010.bc``.

A database that lacks some of these kernels gives no position or no pointing for the
times that they cover.

Registering the host
====================

The host classes import lazily. ``import host_new_horizons`` gives access to
:class:`~host_new_horizons.oops.lorri.NewHorizonsLORRI` without importing OOPS until the
class is first used. Importing ``host_new_horizons.oops`` registers the host with
:class:`~oops.host.Host`, so that :meth:`oops.host.Host.from_file` recognizes a LORRI
image:

.. code-block:: python

   import oops
   import host_new_horizons.oops

   obs = oops.Host.from_file(
       'NHJULO_2001/data/20070110_003071/lor_0030713591_0x633_sci.fit')

Initialization
==============

The first call to :meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.from_file` or
:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.from_index` loads the kernels,
defines the camera's fields of view, and registers the camera frame. To use only the
kernels released by a given date, or to furnish a metakernel instead of the kernels
chosen from the database, call
:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.initialize` before opening the
first image:

.. code-block:: python

   from host_new_horizons import NewHorizonsLORRI

   NewHorizonsLORRI.initialize(asof='2020-01-01')

``initialize`` takes two keywords, both optional and keyword-only:

``asof``
    A date, in ISO form. Only SPICE kernels released on or before it are chosen from the
    database. The default, None, ignores the release dates.

``meta``
    The name of a metakernel. It is furnished in place of the kernels chosen from the
    database. The default, None, furnishes the host's own kernels.

With ``asof``, the ephemerides and C kernels released after the date are left out, so
later images can lack a position or pointing. A date earlier than the release of every
C kernel, 2015 March 12 for those listed above, raises ``ValueError``. The clock kernel
is the newest one released by the date. ``new_horizons_3381.tsc`` was released on 2025
August 7, so an earlier date selects an older clock kernel, whose times drift after the
period it was made from: those of ``new-horizons_1280.tsc``, for example, drift after
2016, by more than 70 ms in 2021, and the C kernels then give the pointing of a moment
that far from the image.

Later calls to :meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.initialize` leave
the first call's definitions and kernels as they are.

Image files and indexes
=======================

The archive itself is found without an environment variable. Each FITS file, PDS3
label, or index is passed by its path or URL, and a remote file is retrieved and cached
when it is read.

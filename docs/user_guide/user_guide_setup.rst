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
The Ring-Moon Systems Node publishes these resources, the kernels and ``SPICE.db``
included, at ``https://storage.googleapis.com/rms-node-oops-resources``, a URL that
``OOPS_RESOURCES`` can name directly.

The host selects its kernels from the database once, for the whole mission from the
launch on 2006 January 19 through 2021: the leap-second kernel, the planetary constants
of the Jupiter and Pluto systems, the spacecraft's instrument and frame kernels, its
predicted and reconstructed ephemerides, and its C kernels. A metakernel can be
furnished in their place (see below). Importing the package loads no kernels.

The spacecraft clock kernel converts the spacecraft's clock counts to times. The host
loads it from a fixed name in ``SPICE_PATH``,
``New-Horizons/SCLK/new_horizons_3381.tsc``, and loads no clock kernel from the
database. The clock kernels that the database lists were measured only through 2016
August, and after that their times drift, by up to 74 ms by the end of 2021. With the host's clock kernel, each
image's clock count gives the start time of its FITS header to 0.0001 ms.

The C kernels give the pointing of the spacecraft, and the database lists them only
through 2015. The host therefore also loads the reconstructed C kernels of 2016 through
2021 from fixed names in the ``New-Horizons/CK-reconstructed`` directory of
``SPICE_PATH``: ``merged_nhpc_2016_v003.bc``, ``merged_nhpc_2017_v014.bc``,
``merged_nhpc_2018_v100.bc``, ``merged_nhpc_2019_v029.bc``,
``merged_nhpc_2020_v016.bc``, and ``merged_nhpc_2021_v010.bc``. They are loaded after
the C kernels of the database.

The ephemerides give the position of the spacecraft. From 2007 September 7 to 2014
December 8, during the cruise from Jupiter to Pluto, the database lists only predicted
ephemerides of the spacecraft. The host therefore also loads the two reconstructed
ephemerides of the cruise from fixed names in ``SPICE_PATH``:
``New-Horizons/SPK-reconstructed/nh_recon_od077_v01.bsp``, through 2012 May 1, and
``New-Horizons/SPK-reconstructed/nh_recon_od117_v01.bsp``, from then on. They take
precedence over the predicted ephemerides for the times they cover. Both also give the
positions of the planets, the first those of Jupiter's moons and the second, from 2013,
those of Pluto's, and these take precedence over the planetary ephemerides.

After 2015 September 27 the database lists only predicted ephemerides, which end in
2019 August, and near the flyby of Arrokoth they give the position only relative to
Arrokoth, whose own ephemeris the database does not list. The host therefore also loads
two more ephemerides from fixed names in ``SPICE_PATH``: the predicted ephemeris from
2019 January 1 on,
``New-Horizons/SPK-predicted/nh_pred_alleph_od164.bsp``, and then the reconstructed
ephemeris of 2015 September 27 through 2019 February 14,
``New-Horizons/SPK-reconstructed/nh_recon_arrokoth_od147_v01.bsp``. They are loaded after
the ephemerides of the database, so that each takes precedence over those for the times
it covers, and the reconstructed one also takes precedence over the predicted one in the
week that both cover. Together with the database, they give the position of the
spacecraft for the whole mission. Both files also give the positions of the planets and
of Arrokoth, and the reconstructed one those of Pluto's moons, and these take precedence
over the planetary ephemerides for the times they cover.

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
kernels that existed before a given date, or to furnish a metakernel instead of the
kernels chosen from the database, call
:meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.initialize` before opening the
first image:

.. code-block:: python

   from host_new_horizons import NewHorizonsLORRI

   NewHorizonsLORRI.initialize(asof='2020-01-01')

``initialize`` takes two keywords, both optional and keyword-only:

``asof``
    A date, in ISO form. Only SPICE kernels that existed before it are chosen from the
    database. The default, None, ignores the release dates.

``meta``
    The name of a metakernel. It is furnished in place of the kernels chosen from the
    database and the ones that the host loads from fixed names. The default, None,
    furnishes the host's own kernels.

The C kernels and ephemerides that the host loads from fixed names have no release date,
so they are loaded whatever the date. A metakernel replaces them, together with the
kernels chosen from the database.

Later calls to :meth:`~host_new_horizons.oops.lorri.NewHorizonsLORRI.initialize` leave
the first call's definitions and kernels as they are.

Image files and indexes
=======================

The archive itself is found without an environment variable. Each FITS file, PDS3
label, or index is passed by its path or URL, and a remote file is retrieved and cached
when it is read.

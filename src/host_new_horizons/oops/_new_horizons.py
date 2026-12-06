##########################################################################################
# host_new_horizons/oops/_new_horizons.py
##########################################################################################
"""The New Horizons mission support that the LORRI host builds on.

It furnishes the mission's SPICE kernels once, for the whole mission, and
:func:`_label_dict` gives the times of a parsed PDS3 label as the text that the label
writes.
"""

import datetime as dt
import re

import julian
import spicedb

import oops

from oops.body import Body
from pdsparser import Pds3Label

# The kinds of kernel in _UNLISTED_KERNELS: the kernel type, the kernel set name, the load
# priority, which is that of the set of the same name without "-UNLISTED" in the SPICE
# database, and the directory of the files under the SPICE resources directory
_SCLK              = ('SCLK', 'NH-SCLK-UNLISTED',             100,
                      'New-Horizons/SCLK/')
_RECONSTRUCTED_CK  = ('CK',  'NH-CK-RECONSTRUCTED-UNLISTED',  100,
                      'New-Horizons/CK-reconstructed/')
_PREDICTED_SPK     = ('SPK', 'NH-SPK-PREDICTED-UNLISTED',      50,
                      'New-Horizons/SPK-predicted/')
_RECONSTRUCTED_SPK = ('SPK', 'NH-SPK-RECONSTRUCTED-UNLISTED', 100,
                      'New-Horizons/SPK-reconstructed/')

# The kernels of the spacecraft that the SPICE database does not list, each with its kind
# and the start and stop of its coverage of the spacecraft: none for the clock kernel,
# which applies to every time; of -98000 from ckcov, with the clock kernel of the table,
# for a C kernel; and of -98 from spkcov for an SP kernel. The database is never changed,
# so the table goes when it is replaced. Every file is furnished after the database's
# kernels of its type, and after the files of its type above it in the table, so that it
# takes precedence over them where they overlap. No release date is known for any of
# them, so the asof date of initialize() never leaves one out.
#
# The clock kernel is the only one furnished: initialize() takes no clock kernel from the
# database. The newest that the database lists has its last clock rate in 2016 August,
# and after that its conversions between clock counts and times are off by an amount that
# grows to 74 ms by the end of 2021, so that a C kernel lookup at an image's time lands
# that far from the image. The clock kernel of the table converts each image's clock
# count to the start time of its FITS header to 0.0001 ms through 2021.
#
# The database lists the C kernels only through 2015, so without the reconstructed C
# kernels of 2016 through 2021 no image taken later has pointing. They are listed by
# start time, so that a later one takes precedence over an earlier one that it overlaps.
#
# Between 2007 September 7 and 2014 December 8 the database lists only predicted SP
# kernels of the spacecraft: its reconstructed ones cover the launch through 2007
# September 7 and the Pluto flyby from 2014 December 8. The two reconstructed SP kernels
# of the cruise fill that gap exactly, the first through 2012 May 1 and the second from
# then on, and overlap no other reconstructed SP kernel. The first gives the same
# positions as the database's predicted SP kernel of the same orbit determination, od077,
# which covers those years; the second differs from the predicted ones by up to about 8
# km. Both also give the positions of the planets, the first those of Jupiter's moons and
# the second, from 2013, those of Pluto's.
#
# After 2015 September 27, where its reconstructed SP kernel of the Pluto flyby ends, the
# database lists only predicted SP kernels of the spacecraft. The last of them ends in
# 2019 August, and near the flyby of Arrokoth it gives the position relative to an
# Arrokoth ephemeris that the database does not list. The predicted SP kernel of the
# table, made after the flyby, covers 2019 January 1 onward, and the reconstructed one
# covers 2015 September 27 through 2019 February 14 and is furnished last, so that it
# takes precedence over the predicted one where both cover a time. Both also give the
# positions of the planets and of Arrokoth, and the reconstructed one those of Pluto's
# moons, for the times they cover; these take precedence over the planetary SP kernels,
# as those of the database's reconstructed SP kernels do.
_UNLISTED_KERNELS = (
    (_SCLK,              'new_horizons_3381.tsc', None, None),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2016_v003.bc',
     '2015-12-31T23:59:38.970', '2016-12-29T22:41:23.338'),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2017_v014.bc',
     '2017-01-07T08:44:56.346', '2017-12-19T07:44:41.693'),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2018_v100.bc',
     '2018-06-05T00:09:43.858', '2019-01-01T00:00:00.068'),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2019_v029.bc',
     '2018-12-31T23:59:59.068', '2019-12-30T11:10:22.425'),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2020_v016.bc',
     '2020-01-02T21:16:56.428', '2021-01-01T00:00:13.789'),
    (_RECONSTRUCTED_CK,  'merged_nhpc_2021_v010.bc',
     '2020-12-31T23:59:13.789', '2021-12-31T21:31:23.144'),
    (_PREDICTED_SPK,     'nh_pred_alleph_od164.bsp',
     '2019-01-01T05:34:31.572', '2033-01-01T11:58:50.816'),
    (_RECONSTRUCTED_SPK, 'nh_recon_od077_v01.bsp',
     '2007-09-07T04:58:54.817', '2012-05-01T13:46:05.194'),
    (_RECONSTRUCTED_SPK, 'nh_recon_od117_v01.bsp',
     '2012-05-01T13:46:05.184', '2014-12-08T05:12:10.384'),
    (_RECONSTRUCTED_SPK, 'nh_recon_arrokoth_od147_v01.bsp',
     '2015-09-27T06:12:36.000', '2019-02-14T21:52:31.000'),
)


class _NewHorizons:
    """An instance-free class to hold New Horizons-specific parameters.

    Attributes:
        START_TIME (str): The start of the period whose kernels are furnished, as an ISO
            date; the launch, 2006 January 19.
        STOP_TIME (str): The end of the period whose kernels are furnished, as an ISO
            date.
        SPACECRAFT_ID (int): The NAIF ID of the New Horizons spacecraft.
        PATH_ID (str): The ID of the spacecraft's registered Path.
        PCK_BODIES (list[int]): The NAIF IDs of the bodies whose PC kernels are
            furnished: the Jupiter and Pluto systems.
        initialized (bool): True after :meth:`initialize` has been called.
    """

    START_TIME = '2006-01-19'
    STOP_TIME  = '2022-01-01'

    SPACECRAFT_ID = -98
    PATH_ID = 'NEW HORIZONS'

    PCK_BODIES = ([5, 9] + list(range(501, 505)) + list(range(514, 517))
                  + list(range(901, 906)))

    initialized = False

    @staticmethod
    def initialize(*, asof=None, meta=None):
        """Furnish the SPICE kernels of the New Horizons mission.

        Defines the Solar System bodies and the Path of the spacecraft,
        :attr:`PATH_ID`. Unless `meta` names a metakernel, the kernels come from the
        spicedb database: the leap seconds, the PC kernels of :attr:`PCK_BODIES`, the
        instrument and frame kernels of the spacecraft, its predicted and reconstructed
        SP kernels, and its C kernels, each for the whole period from :attr:`START_TIME`
        to :attr:`STOP_TIME`. The kernels of the spacecraft that the database does not
        list, the clock kernel, the reconstructed C kernels of 2016 through 2021, the
        reconstructed SP kernels of the cruise from 2007 September to the Pluto flyby,
        and an SP kernel each of the reconstructed and the predicted positions after the
        Pluto flyby, come from the fixed table `_UNLISTED_KERNELS` and are furnished
        after the database's kernels, so that each takes precedence over the database's
        kernels of its type where they overlap. The clock kernel is the only one
        furnished. After the first call, later calls to this function are ignored.

        Parameters:
            asof (str, optional): Only use SPICE kernels that existed before this date;
                None to ignore. The kernels of `_UNLISTED_KERNELS` are the exception:
                neither the table nor the SPICE database gives them a release date, so
                they are furnished whatever the date.
            meta (str, optional): The name of a metakernel to furnish instead of the
                kernels selected from the database and those of `_UNLISTED_KERNELS`.
        """

        if _NewHorizons.initialized:
            return

        time = (_NewHorizons.START_TIME, _NewHorizons.STOP_TIME)
        sc = _NewHorizons.SPACECRAFT_ID

        Body.define_solar_system(*time, asof=asof)

        spicedb.open_db()
        try:
            if meta is None:
                spicedb.furnish_lsk(asof=asof)
                spicedb.furnish_pck(_NewHorizons.PCK_BODIES, asof=asof)
                spicedb.furnish_inst(sc, types=['FK', 'IK'], asof=asof)
                spicedb.furnish_spk(sc, time=time, name='NH-SPK-PREDICTED%', asof=asof)
                spicedb.furnish_spk(sc, time=time, name='NH-SPK-RECONSTRUCTED%',
                                    asof=asof)
                spicedb.furnish_ck(sc, time=time, asof=asof)
                spicedb.furnish_kernels(_unlisted_kernels())
            else:
                spicedb.furnish_by_metafile(meta, time=time, asof=asof)
        finally:
            spicedb.close_db()

        _ = oops.path.SpicePath(_NewHorizons.PATH_ID, 'SSB')

        _NewHorizons.initialized = True

    @staticmethod
    def used_kernels(time, ck=True):
        """The kernels associated with a LORRI observation.

        Parameters:
            time (tuple[float, float]): A (start, stop) tuple of times in seconds TDB.
            ck (bool, optional): True (default) to include CK (pointing) kernels; False to
                exclude them, e.g. for an observation whose pointing came from a custom
                frame or the FITS header rather than SPICE, where any furnished CK is
                unrelated to how the observation was actually pointed.

        Returns:
            list[str]: The basenames of the furnished kernels that apply to the
            observation: those of the spacecraft and of the LORRI instrument, and those
            of any body, that cover the time.
        """

        types = None
        if not ck:
            types = [t for t in spicedb.KERNEL_TYPE_SORT_ORDER if t != 'CK']

        # spicedb compares times in seconds TAI
        time_tai = tuple(julian.tai_from_tdb(t) for t in time)
        return spicedb.used_basenames(types=types, time=time_tai, inst='lorri',
                                      sc=_NewHorizons.SPACECRAFT_ID, bodies=[])

    @staticmethod
    def _reset():
        """Reset the internal parameters, so that the next :meth:`initialize` runs again.

        The kernels stay furnished.
        """

        _NewHorizons.initialized = False


def _unlisted_kernels():
    """The kernels of the spacecraft that the SPICE database does not list.

    Returns:
        list[KernelInfo]: One for each entry of `_UNLISTED_KERNELS`, in table order, with
        the kernel type, kernel set name and load priority of its kind, and named for its
        file in the directory of its kind, which spicedb resolves against the root of the
        SPICE resources, as it does every file named in the SPICE database.
    """

    return [spicedb.KernelInfo([name, None, kernel_type, directory + file, start, stop,
                                None, _NewHorizons.SPACECRAFT_ID, priority, None])
            for ((kernel_type, name, priority, directory), file, start, stop)
            in _UNLISTED_KERNELS]


# The parts of the source text of a PDS3 sequence or set: a quoted string, a delimiter,
# or the text between them, in which a unit such as <KM/(S*S)> is one part of its
# value even if it holds parentheses
_SOURCE_TOKEN = re.compile(r'"[^"]*"|\'[^\']*\'|[(){},]|(?:[^"\'(){},<]|<[^>]*>)+')


def _label_dict(label, options):
    """The content of a parsed PDS3 label, every date and time as the label writes it.

    Parameters:
        label (Pds3Label): The parsed label. If it was parsed without the source text of
            its values, its content is parsed again, with sources True and the method
            and first_suffix of `options`, for that text.
        options (dict[str, Any]): The PDS3 options of the call, with the method.

    Returns:
        dict[str, Any]: The label as a dictionary, as the parser gives it, except that
        every value that the parser gives as a :class:`datetime.date`,
        :class:`datetime.time` or :class:`datetime.datetime`, at any depth and in a list
        or a set too, is the text that the label writes for it, character for
        character, such as "1996-06-03T17:05:38.015Z". A quoted time is the text inside
        its quotes. The "_source" entries are left out unless `options` gives sources
        True, and then each value has its entry, from the label parsed again if `label`
        lacks them. The parser's "_fmt", "_day" and "_sec" entries beside a time are
        kept. An entry whose value is None, the parser's "END", is left out.
    """

    sourced = label.dict
    if not any(key.endswith('_source') for key in sourced):
        sourced = Pds3Label(label.content, method=options['method'], sources=True,
                            first_suffix=options.get('first_suffix', True)).dict
    return _with_source_times(label.as_dict(), sourced,
                              keep=options.get('sources', False))


def _with_source_times(dict_, sourced, *, keep):
    """A dictionary of a PDS3 label with its dates and times as the label writes them.

    Parameters:
        dict_ (dict[str, Any]): The dictionary, or that of one object or group of it. It
            is not modified.
        sourced (dict[str, Any]): The same part of the label, parsed with sources True.
        keep (bool): True to keep the "_source" entries, each one taken from `sourced`
            where `dict_` lacks it.

    Returns:
        dict[str, Any]: A copy of `dict_` in which each value that holds a date or a time
        has it as the text of the "_source" entry of its key, and of the key without
        "_list" for the list beside a set. In a set, only the dates and times are
        replaced. An entry whose value is None is left out.
    """

    result = {}
    for (key, value) in dict_.items():
        if (key.endswith('_source') and not keep) or value is None:
            continue
        if isinstance(value, dict):
            value = _with_source_times(value, sourced[key], keep=keep)
        elif _has_time(value):
            name = key[:-5] if key.endswith('_list') and isinstance(value, list) else key
            text = sourced[name + '_source']
            if isinstance(value, (list, set)):
                text = _source_items(text)
            if isinstance(value, set):
                value = _source_set(value, dict_[key + '_list'], text)
            else:
                value = _source_value(value, text)
        result[key] = value
        source_key = key + '_source'
        if keep and source_key in sourced and source_key not in dict_:
            result[source_key] = sourced[source_key]
    return result


def _has_time(value):
    """True if a value of a parsed PDS3 label is a date or a time, or holds one.

    Parameters:
        value (Any): The value.

    Returns:
        bool: True for a :class:`datetime.date`, :class:`datetime.time` or
        :class:`datetime.datetime`, or a list or set that holds one at any depth.
    """

    if isinstance(value, (list, set)):
        return any(_has_time(item) for item in value)
    return isinstance(value, (dt.date, dt.time))


def _source_items(text):
    """The source text of each element of a PDS3 sequence or set.

    Parameters:
        text (str): The source text of the sequence or set, as the parser gives it, such
            as "(2005-001T00:00:00, 2005-002T00:00:00)". A value's unit, such as
            <KM/(S*S)>, is part of the text of its element.

    Returns:
        list: The text of each element, without surrounding blanks; a list of them for
        each inner sequence of a 2-D sequence.
    """

    stack = [[]]
    for token in _SOURCE_TOKEN.findall(text):
        if token in {'(', '{'}:
            stack.append([])
        elif token in {')', '}'}:
            items = stack.pop()
            stack[-1].append(items)
        elif token != ',' and token.strip():
            stack[-1].append(token.strip())
    return stack[0][0]


def _source_set(members, listed, texts):
    """A set of a parsed PDS3 label with each date and time in it as its source text.

    Parameters:
        members (set[Any]): The set, as the parser gives it.
        listed (list[Any]): The members of the set as the parser lists them beside it,
            in the order of the label and without their units.
        texts (list[str]): The source text of each member of `listed`, as
            :func:`_source_items` gives them.

    Returns:
        set[Any]: `members` with each date and time replaced by its source text. Every
        other member, such as a number with its unit, is the member of `members`.
    """

    times = {text for (item, text) in zip(listed, texts, strict=True) if _has_time(item)}
    return {item for item in members if not _has_time(item)} | times


def _source_value(value, source):
    """A value of a parsed PDS3 label with each date and time in it as its source text.

    Parameters:
        value (Any): The value, or a list of values, at any depth.
        source (str | list): The source text of the value, or that of each element of
            the list, as :func:`_source_items` gives them.

    Returns:
        Any: The value with each date and time replaced by its source text.
    """

    if isinstance(value, list):
        return [_source_value(item, text) for (item, text) in zip(value, source,
                                                                  strict=True)]
    if isinstance(value, (dt.date, dt.time)):
        return source
    return value

##########################################################################################

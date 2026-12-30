##########################################################################################
# host_new_horizons/oops/_new_horizons.py
##########################################################################################
"""The New Horizons mission support that the LORRI host builds on.

It furnishes the mission's SPICE kernels once, for the whole mission, gives the
spacecraft clock readings of an observation's exposure, and :func:`_label_dict` gives the
times of a parsed PDS3 label as the text that the label writes.
"""

import datetime as dt
import re

import cspyce
import julian
import spicedb

import oops

from oops.body import Body
from oops.surface import NullSurface
from pdsparser import Pds3Label


class _NewHorizons:
    """An instance-free class to hold New Horizons-specific parameters.

    Attributes:
        START_TIME (str): The start of the period whose kernels are furnished, as an ISO
            date; the launch, 2006 January 19.
        STOP_TIME (str): The end of the period whose kernels are furnished, as an ISO
            date.
        SPACECRAFT_ID (int): The NAIF ID of the New Horizons spacecraft.
        ARROKOTH_ID (int): The NAIF ID of Arrokoth, 2014 MU69.
        PLUTO_PHASE_START (str): The UTC date, as an ISO date, at which the Pluto
            encounter's bodies take over from those of the Jupiter encounter in
            :meth:`used_kernels`.
        ARROKOTH_PHASE_START (str): The UTC date, as an ISO date, at which Arrokoth takes
            over from the Pluto system in :meth:`used_kernels`.
        PATH_ID (str): The ID of the spacecraft's registered Path.
        PCK_BODIES (list[int]): The NAIF IDs of the bodies whose PC kernels are
            furnished: the Jupiter and Pluto systems.
        initialized (bool): True after :meth:`initialize` has been called.
    """

    START_TIME = '2006-01-19'
    STOP_TIME  = '2022-01-01'

    SPACECRAFT_ID = -98
    PATH_ID = 'NEW HORIZONS'
    ARROKOTH_ID = 2486958

    # These two dates split the cruise between the encounters: the Jupiter system for
    # times before the first, Pluto from the first to the second, and Arrokoth from the
    # second on. Both fall in the long cruise, far from any encounter.
    PLUTO_PHASE_START    = '2010-01-01'
    ARROKOTH_PHASE_START = '2017-01-01'

    PCK_BODIES = ([5, 9] + list(range(501, 505)) + list(range(514, 517))
                  + list(range(901, 906)))

    initialized = False

    @staticmethod
    def initialize(*, asof=None, meta=None):
        """Furnish the SPICE kernels of the New Horizons mission.

        Defines the Solar System bodies, Arrokoth as a body with a position and no
        surface, and the Path of the spacecraft, :attr:`PATH_ID`. Unless `meta` names a
        metakernel, the kernels come from the spicedb database: the leap seconds, the PC
        kernels of :attr:`PCK_BODIES`, the clock, frame and instrument kernels of the
        spacecraft, its predicted SP kernels (the sets named NH-SPK-PREDICTED), then its
        reconstructed SP kernels (the sets named NH-SPK-RECONSTRUCTED), which therefore
        take precedence over the predicted ones where both cover a time, and its C
        kernels, each for the whole period from :attr:`START_TIME` to
        :attr:`STOP_TIME`. Arrokoth's position comes from the spacecraft's SP kernels.
        The kernels give no shape for Arrokoth, so it has a null surface of radius zero,
        and surface backplanes are not available for it.

        The predicted SP kernel nh_pred_alleph_od164.bsp, gives the spacecraft from
        2019, but it also gives the Sun and the planetary barycenters from 1993 to 2050.
        Because it is furnished after the planetary SP kernels, it replaces them for the
        Sun and the barycenters over that whole span, at every time of the mission. The
        directions of targets from the spacecraft are unchanged by this; only positions
        relative to the Sun or a barycenter move, by about 1,000 km for Pluto from the
        Sun.

        After the first call, later calls to this function are ignored.

        Parameters:
            asof (str, optional): Only use SPICE kernels released on or before this
                date; None to ignore. A kind of kernel of which none was released by
                the date is selected as without a date. The clock kernel is the newest
                released by the date, so an early date selects an older clock kernel.
            meta (str, optional): The name of a metakernel to furnish instead of the
                kernels selected from the database.
        """

        if _NewHorizons.initialized:
            return

        time = (_NewHorizons.START_TIME, _NewHorizons.STOP_TIME)
        sc = _NewHorizons.SPACECRAFT_ID

        Body.define_solar_system(*time, asof=asof)
        Body.define_small_body(_NewHorizons.ARROKOTH_ID, 'ARROKOTH')

        # The kernels give Arrokoth no radii, so oops would fall back to a sphere of
        # radius 1 km, and a surface backplane would be wrong without any error
        arrokoth = Body.lookup('ARROKOTH')
        arrokoth.apply_surface(NullSurface(arrokoth.path, arrokoth.frame), 0., 0.)

        spicedb.open_db()
        try:
            if meta is None:
                spicedb.furnish_lsk(asof=asof)
                spicedb.furnish_pck(_NewHorizons.PCK_BODIES, asof=asof)
                spicedb.furnish_inst(sc, asof=asof)
                spicedb.furnish_spk(sc, time=time, name='NH-SPK-PREDICTED%', asof=asof)
                spicedb.furnish_spk(sc, time=time, name='NH-SPK-RECONSTRUCTED%',
                                    asof=asof)
                spicedb.furnish_ck(sc, time=time, asof=asof)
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
            of the bodies of the encounter that contains the start of the time, that
            cover the time. The bodies are the Jupiter system (the planet, its
            barycenter, and its loaded moons) before :attr:`PLUTO_PHASE_START`, the Pluto
            system from then until :attr:`ARROKOTH_PHASE_START`, and Arrokoth from then
            on.
        """

        # The encounter of the start of the time, by the UTC date
        start = julian.tai_from_tdb(time[0])
        if start < julian.tai_from_iso(_NewHorizons.PLUTO_PHASE_START):
            targets = ['JUPITER']
        elif start < julian.tai_from_iso(_NewHorizons.ARROKOTH_PHASE_START):
            targets = ['PLUTO']
        else:
            targets = []

        # A planet's system: the planet, its barycenter, and its loaded moons
        bodies = []
        for target in targets:
            body = cspyce.bodn2c(target)
            bodies += [body // 100, body]
            bodies += getattr(Body, target + '_MOONS_LOADED', [])
        if not targets:
            bodies = [_NewHorizons.ARROKOTH_ID]

        types = None
        if not ck:
            types = [t for t in spicedb.KERNEL_TYPE_SORT_ORDER if t != 'CK']

        # spicedb compares times in seconds TAI
        time_tai = tuple(julian.tai_from_tdb(t) for t in time)
        return spicedb.used_basenames(types=types, time=time_tai, inst='lorri',
                                      sc=_NewHorizons.SPACECRAFT_ID, bodies=bodies)

    @staticmethod
    def insert_exposure_sclk(obs):
        """Insert the spacecraft clock readings of an observation's exposure.

        The subfields `exposure_start_sclk`, `exposure_midtime_sclk` and
        `exposure_end_sclk` are the spacecraft clock at ``obs.time[0]``, ``obs.midtime``
        and ``obs.time[1]``, the start, the middle and the end of the observation's
        exposure as built, after any `cadence` or `timeshift` override. Each is the text
        that ``cspyce.sce2s`` gives for its time with the New Horizons spacecraft clock,
        -98, partition included, such as "1/0030713585:49000". A subfield is left out when
        the clock kernel does not cover its time, which ``cspyce.sce2s`` reports as
        SPICE(VALUEOUTOFRANGE); each of the three is decided on its own.

        Parameters:
            obs (oops.Observation): The observation, which is given the subfields.

        Raises:
            KeyError | RuntimeError: If no spacecraft clock kernel is furnished; the
                type depends on the error action of cspyce.
        """

        for (name, tdb) in (('exposure_start_sclk'  , obs.time[0]),
                            ('exposure_midtime_sclk', obs.midtime),
                            ('exposure_end_sclk'    , obs.time[1])):
            # cspyce raises ValueError or RuntimeError, depending on its error action;
            # only SPICE(VALUEOUTOFRANGE), a time outside every partition, is skipped
            try:
                sclk = cspyce.sce2s(_NewHorizons.SPACECRAFT_ID, float(tdb))
            except (ValueError, RuntimeError) as err:
                if 'SPICE(VALUEOUTOFRANGE)' not in str(err):
                    raise
                continue
            obs.insert_subfield(name, sclk)

    @staticmethod
    def _reset():
        """Reset the internal parameters, so that the next :meth:`initialize` runs again.

        The kernels stay furnished.
        """

        _NewHorizons.initialized = False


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

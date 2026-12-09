##########################################################################################
# tests/oops/test_new_horizons.py
##########################################################################################
"""Tests for the New Horizons mission support, host_new_horizons.oops._new_horizons."""

from typing import Any

import julian
import pytest
import spicedb
from conftest import FakeSpice, FakeSpiceDB
from pdsparser import Pds3Label

import oops

from host_new_horizons.oops._new_horizons import _NewHorizons, _label_dict

MISSION = ('2006-01-19', '2022-01-01')


def test_initialize_defines_the_solar_system(fake_spice: FakeSpice) -> None:
    """The bodies are defined for the whole mission, as of the given date."""

    _NewHorizons.initialize(asof='2020-01-01')
    assert fake_spice.solar_system == [(MISSION, {'asof': '2020-01-01'})]


def test_initialize_defines_arrokoth(fake_spice: FakeSpice) -> None:
    """Arrokoth is defined as a small body by its NAIF ID."""

    _NewHorizons.initialize()
    assert fake_spice.small_bodies == [((2486958, 'ARROKOTH'), {})]


def test_initialize_defines_the_spacecraft_path(fake_spice: FakeSpice) -> None:
    """The spacecraft path is registered relative to the barycenter."""

    _NewHorizons.initialize()
    assert fake_spice.spice_paths == [('NEW HORIZONS', 'SSB')]


def test_initialize_furnishes_the_database_kernels(fake_spicedb: FakeSpiceDB) -> None:
    """Every kernel comes from the database, for the whole mission, as of the given date:
    the clock kernel with the frame and instrument kernels, and the reconstructed SP
    kernels after the predicted ones."""

    _NewHorizons.initialize(asof='2020-01-01')
    asof = '2020-01-01'
    assert fake_spicedb.calls == [
        ('open_db', (), {}),
        ('furnish_lsk', (), {'asof': asof}),
        ('furnish_pck', (_NewHorizons.PCK_BODIES,), {'asof': asof}),
        ('furnish_inst', (-98,), {'asof': asof}),
        ('furnish_spk', (-98,), {'time': MISSION, 'name': 'NH-SPK-PREDICTED%',
                                 'asof': asof}),
        ('furnish_spk', (-98,), {'time': MISSION, 'name': 'NH-SPK-RECONSTRUCTED%',
                                 'asof': asof}),
        ('furnish_ck', (-98,), {'time': MISSION, 'asof': asof}),
        ('close_db', (), {}),
    ]


def test_pck_bodies_are_the_jupiter_and_pluto_systems() -> None:
    """The PC kernels cover the Jupiter and Pluto systems."""

    assert _NewHorizons.PCK_BODIES == [5, 9, 501, 502, 503, 504, 514, 515, 516, 901, 902,
                                       903, 904, 905]


def test_initialize_with_a_metakernel(fake_spicedb: FakeSpiceDB) -> None:
    """A metakernel replaces the database selection."""

    _NewHorizons.initialize(meta='nh.tm')
    assert fake_spicedb.calls == [('open_db', (), {}),
                                  ('furnish_by_metafile', ('nh.tm',),
                                   {'time': MISSION, 'asof': None}),
                                  ('close_db', (), {})]


def test_initialize_closes_the_database_after_a_failure(fake_spicedb: FakeSpiceDB,
                                                        monkeypatch: pytest.MonkeyPatch
                                                        ) -> None:
    """The database is closed even when furnishing fails."""

    def fail(*args: object, **kwargs: object) -> list[str]:
        """Raise the error of a database that cannot be read."""

        raise OSError('no database')

    monkeypatch.setattr(spicedb, 'furnish_lsk', fail)
    with pytest.raises(OSError, match='no database'):
        _NewHorizons.initialize()
    assert fake_spicedb.calls[-1][0] == 'close_db'


def test_used_kernels_asks_spicedb_by_tai_for_the_encounter(
        fake_spicedb: FakeSpiceDB, monkeypatch: pytest.MonkeyPatch) -> None:
    """The kernels are those of the spacecraft, LORRI, and the Jupiter system over the
    time, in TAI, for a time of the Jupiter encounter."""

    monkeypatch.setattr(oops.Body, 'JUPITER_MOONS_LOADED', [501, 502])
    tdb = julian.tdb_from_iso('2007-02-28T05:43:00')
    assert _NewHorizons.used_kernels((tdb, tdb + 1.)) == fake_spicedb.used
    assert fake_spicedb.named('used_basenames') == [((), {
        'types': None, 'time': (julian.tai_from_tdb(tdb), julian.tai_from_tdb(tdb + 1.)),
        'inst': 'lorri', 'sc': -98, 'bodies': [5, 599, 501, 502]})]


def used_bodies(fake_spicedb: FakeSpiceDB, iso: str) -> list[int]:
    """The bodies that used_kernels() passes for a one-second time at a UTC time."""

    tdb = julian.tdb_from_iso(iso)
    _NewHorizons.used_kernels((tdb, tdb + 1.))
    bodies: list[int] = fake_spicedb.named('used_basenames')[-1][1]['bodies']
    return bodies


def test_used_kernels_in_the_pluto_period(fake_spicedb: FakeSpiceDB,
                                          monkeypatch: pytest.MonkeyPatch) -> None:
    """The Pluto system's planet, barycenter and loaded moons are asked for."""

    monkeypatch.setattr(oops.Body, 'PLUTO_MOONS_LOADED', [901, 902])
    assert used_bodies(fake_spicedb, '2015-07-14T11:49:00') == [9, 999, 901, 902]


def test_used_kernels_in_the_arrokoth_period(fake_spicedb: FakeSpiceDB) -> None:
    """Arrokoth alone is asked for."""

    assert used_bodies(fake_spicedb, '2019-01-01T05:33:00') == [2486958]


@pytest.mark.parametrize(('iso', 'expected'), [
    ('2009-12-31T23:59:00', [5, 599]),
    ('2010-01-01T00:00:00', [9, 999]),
    ('2016-12-31T23:59:00', [9, 999]),
    ('2017-01-01T00:00:00', [2486958]),
], ids=['before-pluto', 'pluto-start', 'before-arrokoth', 'arrokoth-start'])
def test_used_kernels_boundaries(fake_spicedb: FakeSpiceDB, iso: str,
                                 expected: list[int]) -> None:
    """The periods split at the UTC dates of the two constants."""

    assert used_bodies(fake_spicedb, iso) == expected


def test_arrokoth_has_no_surface(monkeypatch: pytest.MonkeyPatch) -> None:
    """Whatever surface the oops definition of Arrokoth gives it is replaced by a null
    surface of radius zero on its own path and frame."""

    def define(spice_id: int, name: str) -> None:
        """Define the body with the 1 km spheroid that oops falls back to."""

        path = oops.path.FixedPath((0., 0., 0.), oops.Path.SSB, oops.Frame.J2000,
                                   path_id=name)
        body = oops.Body(name, path, oops.Frame.J2000)
        spheroid = oops.surface.Spheroid(path, oops.Frame.J2000, (1., 1.))
        body.apply_surface(spheroid, 1., 1.)

    monkeypatch.setattr(oops.Body, 'define_small_body', staticmethod(define))
    _NewHorizons.initialize()
    arrokoth = oops.Body.lookup('ARROKOTH')
    assert isinstance(arrokoth.surface, oops.surface.NullSurface)
    assert arrokoth.surface.origin == arrokoth.path
    assert arrokoth.surface.frame == arrokoth.frame
    assert arrokoth.radius == 0.
    assert arrokoth.inner_radius == 0.


def test_used_kernels_leaves_out_the_cks_on_request(fake_spicedb: FakeSpiceDB) -> None:
    """Without ck, every kernel type but CK is asked for."""

    _NewHorizons.used_kernels((0., 1.), ck=False)
    types = fake_spicedb.named('used_basenames')[-1][1]['types']
    assert types == [t for t in spicedb.KERNEL_TYPE_SORT_ORDER if t != 'CK']
    assert 'SPK' in types


def test_initialize_runs_once(fake_spice: FakeSpice) -> None:
    """A second call does nothing."""

    _NewHorizons.initialize()
    _NewHorizons.initialize(asof='2020-01-01')
    assert len(fake_spice.solar_system) == 1


def test_reset_lets_initialize_run_again(fake_spice: FakeSpice) -> None:
    """After a reset, the next call furnishes again."""

    _NewHorizons.initialize()
    _NewHorizons._reset()
    _NewHorizons.initialize()
    assert len(fake_spice.solar_system) == 2

##########################################################################################
# _label_dict()
##########################################################################################


def times_as_text(*lines: str, parsed_with_sources: bool = True,
                  **options: Any) -> Any:
    """_label_dict() of a label that holds `lines`, parsed strictly with sources unless
    `parsed_with_sources` is False, under the call's PDS3 `options`."""

    text = '\n'.join(['PDS_VERSION_ID = PDS3', *lines, 'END', ''])
    label = Pds3Label(text, method='strict', sources=parsed_with_sources)
    return _label_dict(label, {'method': 'strict', **options})


def test_label_dict_leaves_out_the_end_entry() -> None:
    """The parser's END entry has no value and is not in the dictionary."""

    assert 'END' not in times_as_text('T = 1996-06-26')


@pytest.mark.parametrize(('line', 'expected'), [
    ('T = 1996-06-26T08:46:04.890Z', '1996-06-26T08:46:04.890Z'),
    ('T = 1996-178T08:46:04.89', '1996-178T08:46:04.89'),
    ('T = 1996-06-26', '1996-06-26'),
    ('T = 08:46:04', '08:46:04'),
    ('T = "1996-06-26T08:46:04Z"', '1996-06-26T08:46:04Z'),
    ('T = (1996-06-26T08:46Z, "a, (b)", 5 <S>)', ['1996-06-26T08:46Z', 'a, (b)', 5]),
    ('T = ((1996-06-26, 1), (1997-001T00:00, 2))',
     [['1996-06-26', 1], ['1997-001T00:00', 2]]),
    ('T = {1996-06-26T08:46Z}', {'1996-06-26T08:46Z'}),
    ('T = (1996-06-26, 5 <KM/(S*S)>)', ['1996-06-26', 5]),
    ('T = {1996-06-26, 5 <S>}', {'1996-06-26', (5, '<S>')}),
], ids=['date-time', 'day-of-year', 'date', 'time', 'quoted', 'sequence', '2-D', 'set',
        'unit-with-parentheses', 'set-with-a-unit'])
def test_label_time_is_its_text(line: str, expected: Any) -> None:
    """Each kind of time, also in a sequence or set, is the text the label writes."""

    assert times_as_text(line)['T'] == expected


def test_label_set_list_gives_its_times_as_texts_in_order() -> None:
    """The list beside a set gives the texts in the label's order."""

    label = times_as_text('T = {1996-06-26, 1995-001}')
    assert label['T_list'] == ['1996-06-26', '1995-001']


def test_label_time_in_an_object_is_its_text() -> None:
    """A time inside an OBJECT is the text the label writes."""

    label = times_as_text('OBJECT = IMAGE', 'T = 1996-06-26T08:46:04Z',
                          'END_OBJECT = IMAGE')
    assert label['IMAGE']['T'] == '1996-06-26T08:46:04Z'


@pytest.mark.parametrize(('key', 'expected'), [
    ('T_fmt', '1996-06-26T08:46:04.890'), ('T_day', -1284), ('T_sec', 31564.89),
])
def test_label_time_keeps_the_parser_keys(key: str, expected: Any) -> None:
    """The parser's _fmt, _day and _sec keys beside a time are kept."""

    assert times_as_text('T = 1996-06-26T08:46:04.890Z')[key] == expected


def test_label_sources_are_left_out_by_default() -> None:
    """The _source keys are left out unless the options ask for them."""

    assert 'T_source' not in times_as_text('T = 1996-06-26T08:46:04.890Z')


def test_label_sources_are_kept_when_asked_for() -> None:
    """The _source keys are kept when the options give sources=True."""

    label = times_as_text('T = 1996-06-26T08:46:04.890Z', sources=True)
    assert label['T_source'] == '1996-06-26T08:46:04.890Z'


def test_label_without_sources_is_parsed_again() -> None:
    """A label parsed without sources is parsed again for the text of its times."""

    label = times_as_text('T = 1996-06-26T08:46:04.890Z', parsed_with_sources=False)
    assert label['T'] == '1996-06-26T08:46:04.890Z'


def test_label_without_sources_gives_the_sources_asked_for() -> None:
    """A label parsed without sources gives the _source keys, in an OBJECT too, when
    the options give sources=True."""

    label = times_as_text('T = 1996-06-26', 'OBJECT = IMAGE', 'T = 1996-06-26T08:46:04Z',
                          'END_OBJECT = IMAGE', parsed_with_sources=False, sources=True)
    assert label['T_source'] == '1996-06-26'
    assert label['IMAGE']['T_source'] == '1996-06-26T08:46:04Z'

##########################################################################################

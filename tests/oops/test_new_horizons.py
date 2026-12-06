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

from host_new_horizons.oops._new_horizons import _NewHorizons, _label_dict

MISSION = ('2006-01-19', '2022-01-01')

# The kernels of the spacecraft that the SPICE database does not list, by type and file,
# in load order: the reconstructed SP kernels after the predicted one
UNLISTED_KERNELS = [
    ('SCLK', 'New-Horizons/SCLK/new_horizons_3381.tsc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2016_v003.bc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2017_v014.bc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2018_v100.bc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2019_v029.bc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2020_v016.bc'),
    ('CK',  'New-Horizons/CK-reconstructed/merged_nhpc_2021_v010.bc'),
    ('SPK', 'New-Horizons/SPK-predicted/nh_pred_alleph_od164.bsp'),
    ('SPK', 'New-Horizons/SPK-reconstructed/nh_recon_od077_v01.bsp'),
    ('SPK', 'New-Horizons/SPK-reconstructed/nh_recon_od117_v01.bsp'),
    ('SPK', 'New-Horizons/SPK-reconstructed/nh_recon_arrokoth_od147_v01.bsp'),
]


def calls_by_file(fake_spicedb: FakeSpiceDB) -> list[tuple[str, tuple[Any, ...],
                                                           dict[str, Any]]]:
    """The spicedb calls, with the kernels passed to furnish_kernels as their types and
    files."""

    return [(name, ([(kernel.kernel_type, kernel.filespec) for kernel in args[0]],)
             if name == 'furnish_kernels' else args, kwargs)
            for (name, args, kwargs) in fake_spicedb.calls]


def test_initialize_defines_the_solar_system(fake_spice: FakeSpice) -> None:
    """The bodies are defined for the whole mission, as of the given date."""

    _NewHorizons.initialize(asof='2020-01-01')
    assert fake_spice.solar_system == [(MISSION, {'asof': '2020-01-01'})]


def test_initialize_defines_the_spacecraft_path(fake_spice: FakeSpice) -> None:
    """The spacecraft path is registered relative to the barycenter."""

    _NewHorizons.initialize()
    assert fake_spice.spice_paths == [('NEW HORIZONS', 'SSB')]


def test_initialize_furnishes_the_database_kernels(fake_spicedb: FakeSpiceDB) -> None:
    """The database kernels are furnished for the whole mission, as of the given date,
    without its clock kernel, and the kernels it does not list after its own."""

    _NewHorizons.initialize(asof='2020-01-01')
    asof = '2020-01-01'
    assert calls_by_file(fake_spicedb) == [
        ('open_db', (), {}),
        ('furnish_lsk', (), {'asof': asof}),
        ('furnish_pck', (_NewHorizons.PCK_BODIES,), {'asof': asof}),
        ('furnish_inst', (-98,), {'types': ['FK', 'IK'], 'asof': asof}),
        ('furnish_spk', (-98,), {'time': MISSION, 'name': 'NH-SPK-PREDICTED%',
                                 'asof': asof}),
        ('furnish_spk', (-98,), {'time': MISSION, 'name': 'NH-SPK-RECONSTRUCTED%',
                                 'asof': asof}),
        ('furnish_ck', (-98,), {'time': MISSION, 'asof': asof}),
        ('furnish_kernels', (UNLISTED_KERNELS,), {}),
        ('close_db', (), {}),
    ]


def test_initialize_furnishes_the_unlisted_kernels_whatever_the_date(
        fake_spicedb: FakeSpiceDB) -> None:
    """The kernels that the database does not list have no release date, so a date
    before all of them leaves none out."""

    _NewHorizons.initialize(asof='2006-02-01')
    assert calls_by_file(fake_spicedb)[-2] == ('furnish_kernels', (UNLISTED_KERNELS,),
                                               {})


def test_pck_bodies_are_the_jupiter_and_pluto_systems() -> None:
    """The PC kernels cover the Jupiter and Pluto systems."""

    assert _NewHorizons.PCK_BODIES == [5, 9, 501, 502, 503, 504, 514, 515, 516, 901, 902,
                                       903, 904, 905]


def test_initialize_with_a_metakernel(fake_spicedb: FakeSpiceDB) -> None:
    """A metakernel replaces the database selection and the kernels it does not list."""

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


def test_used_kernels_asks_spicedb_by_tai_for_the_spacecraft(
        fake_spicedb: FakeSpiceDB) -> None:
    """The kernels are those of the spacecraft and LORRI over the time, in TAI."""

    tdb = julian.tdb_from_iso('2015-07-14T11:49:00')
    assert _NewHorizons.used_kernels((tdb, tdb + 1.)) == fake_spicedb.used
    assert fake_spicedb.named('used_basenames') == [((), {
        'types': None, 'time': (julian.tai_from_tdb(tdb), julian.tai_from_tdb(tdb + 1.)),
        'inst': 'lorri', 'sc': -98, 'bodies': []})]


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

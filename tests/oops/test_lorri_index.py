##########################################################################################
# tests/oops/test_lorri_index.py
##########################################################################################
"""Tests of NewHorizonsLORRI.from_index(), on the cut-down metadata index NHJULO_2001 and
its supplement, and on rows given directly."""

import pathlib
import shutil
from typing import Any

import julian
import oops
import pytest
from conftest import TEST_FILES, FakeSclk, FakeSpiceDB

from host_new_horizons.oops.lorri import NewHorizonsLORRI

INDEX = TEST_FILES / 'NHJULO_2001_index_edited.lbl'
SUPPLEMENT_NAME = 'NHJULO_2001_supplemental_index_edited'

# A row of an index merged with its supplement, as a caller might give it
ROW = {
    'VOLUME_ID'                   : 'NHJULO_2001',
    'FILE_SPECIFICATION_NAME'     : 'data/20070110_003070/lor_0030702839_0x630_sci.lbl',
    'START_TIME'                  : '2007-01-10T02:42:01.360',
    'EXPOSURE_DURATION'           : 0.5,
    'BINNING_MODE'                : '4x4',
    'TARGET_NAME'                 : 'JUPITER',
    'SPACECRAFT_CLOCK_START_COUNT': '1/0030702838:48850',
    'SPACECRAFT_CLOCK_STOP_COUNT' : '1/0030702839:00000',
}


def index_files() -> list[str]:
    """The FILE_SPECIFICATION_NAME of every row of the index table, in order."""

    lines = INDEX.with_suffix('.tab').read_text().splitlines()
    return [line.split(',')[1].strip('" ') for line in lines]


def observations(**kwargs: Any) -> list[oops.observation.Snapshot]:
    """The observations of the cut-down index."""

    return list(NewHorizonsLORRI.from_index(INDEX, **kwargs))


def row_observation(**changes: Any) -> oops.observation.Snapshot:
    """The observation of :data:`ROW` with the given changes, given as row_dicts."""

    (obs,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW | changes])
    assert isinstance(obs, oops.observation.Snapshot)
    return obs


def test_returns_an_iterator() -> None:
    """from_index returns an iterator, which a caller wraps in list() for len()."""

    rows = NewHorizonsLORRI.from_index(INDEX)
    assert iter(rows) is rows


def test_every_row_in_index_order() -> None:
    """Every row gives an observation, in the index's order."""

    names = [obs.basename for obs in observations()]
    assert names == [name.rpartition('/')[2] for name in index_files()]


def test_filepath_is_the_relative_label_path() -> None:
    """`filepath` joins VOLUME_ID and FILE_SPECIFICATION_NAME as the index gives them."""

    obs = observations()[0]
    assert obs.filepath == 'NHJULO_2001/data/20070110_003070/lor_0030702839_0x630_sci.lbl'


def test_row_has_no_file_urls() -> None:
    """A row names no file beyond its relative path."""

    obs = observations()[0]
    assert {'image_url', 'image_abspath', 'label_url', 'label_abspath'} & set(
        obs.subfields) == set()


def test_dict_is_the_row_with_its_masks() -> None:
    """`dict` is the merged row as the tables give it, with the "_mask" entries."""

    obs = observations()[0]
    assert 'BINNING_MODE_mask' in obs.dict


def test_index_value_wins_over_the_supplements() -> None:
    """Where both tables give a column, the row has the index's value."""

    obs = observations()[0]
    assert obs.dict['SPACECRAFT_CLOCK_START_COUNT'] == '1/0030702838:48850'


def test_a_declared_null_stays_in_dict_as_the_table_gives_it() -> None:
    """A column that holds a declared null text appears in `dict` with that text."""

    obs = row_observation(FILTER_NAME='N/A')
    assert obs.dict['FILTER_NAME'] == 'N/A'


def test_clock_counts_as_the_row_gives_them() -> None:
    """The clock-count subfields are the row's, with the index's partition."""

    obs = observations()[0]
    assert obs.spacecraft_clock_stop_count == '1/0030702839:00000'


EXPOSURE_SCLK = ('exposure_start_sclk', 'exposure_midtime_sclk', 'exposure_end_sclk')

# The time in seconds TDB of the START_TIME of ROW
ROW_START = julian.tdb_from_tai(julian.tai_from_iso(ROW['START_TIME']))


def test_exposure_sclk_of_a_row() -> None:
    """The clock readings are sce2s's text for the start, middle and end of the row's
    exposure."""

    obs = row_observation()
    assert tuple(getattr(obs, name) for name in EXPOSURE_SCLK) == (
        '1/221668986.544', '1/221668986.794', '1/221668987.044')


def test_exposure_sclk_of_the_index() -> None:
    """A row of the index gives the clock readings too."""

    obs = observations()[0]
    assert set(EXPOSURE_SCLK) <= set(obs.subfields)


def test_exposure_sclk_follows_the_timeshift() -> None:
    """The readings are of the exposure that a timeshift of the times moves."""

    (obs,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], timeshift=(-10., 'T'))
    assert obs.exposure_start_sclk == '1/221668976.544'


def test_exposure_sclk_follows_the_cadence_override() -> None:
    """The readings are of the exposure of a cadence override."""

    (obs,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW],
                                         cadence=oops.cadence.SnapCadence(1000., 2.))
    assert obs.exposure_end_sclk == '1/1002.000'


def test_exposure_sclk_outside_the_clock(fake_sclk: FakeSclk) -> None:
    """Only the reading whose time the clock kernel does not cover is absent."""

    fake_sclk.stop = ROW_START + 0.3
    obs = row_observation()
    assert set(EXPOSURE_SCLK) & set(obs.subfields) == {'exposure_start_sclk',
                                                       'exposure_midtime_sclk'}


def test_exposure_sclk_without_a_clock_kernel(fake_sclk: FakeSclk) -> None:
    """Without a clock kernel, sce2s's KeyError is raised at the row."""

    fake_sclk.loaded = False
    rows = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW])
    with pytest.raises(KeyError, match=r'SPICE\(KERNELVARNOTFOUND\)'):
        next(rows)


def test_times_from_the_row() -> None:
    """The exposure starts at START_TIME and lasts EXPOSURE_DURATION."""

    obs = observations()[0]
    start = julian.tdb_from_tai(julian.tai_from_iso('2007-01-10T02:42:01.360'))
    assert obs.time == pytest.approx((start, start + 0.003))


def test_fov_from_a_lower_case_binning_mode() -> None:
    """BINNING_MODE is looked up without regard to case."""

    obs = row_observation(BINNING_MODE='4x4')
    assert tuple(obs.fov.uv_shape.vals) == (256, 256)


def test_fov_type() -> None:
    """The FOV type applies to every row."""

    (obs,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], fov_type='flat')
    assert isinstance(obs.fov.fov, oops.fov.FlatFOV)


def test_zero_exposure_row_loads() -> None:
    """A row with an exposure of zero gives an observation with an exposure of zero."""

    obs = row_observation(EXPOSURE_DURATION=0.)
    assert obs.texp == 0.


def test_no_calibration() -> None:
    """A row gets no calibration, because the tables do not give RSOLAR."""

    obs = row_observation()
    assert obs.calibrations == []


def test_target_from_the_row() -> None:
    """The target body comes from TARGET_NAME by the same rules as from_file."""

    obs = row_observation(TARGET_NAME='J1 IO')
    assert obs.target == 'IO'


def test_row_subfields() -> None:
    """A row has the SPICE and C kernel subfields of a file."""

    obs = row_observation()
    assert obs.ck_object_id == -98000


def test_row_pointing_from_the_c_kernels() -> None:
    """A row's frame is the camera frame NH_LORRI."""

    obs = row_observation()
    assert obs.frame == oops.Frame.as_wayframe('NH_LORRI')


def test_frame_override_on_every_row() -> None:
    """A frame override is used as given on every row."""

    cmatrix = oops.frame.Cmatrix(oops.Matrix3.IDENTITY)
    (obs,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], frame=cmatrix)
    assert obs.frame is cmatrix


def test_select_on_every_row() -> None:
    """select applies to each row's observation."""

    (chosen,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], select=slice(None))
    assert isinstance(chosen, tuple)


def test_select_a_name_is_refused() -> None:
    """A name raises OopsValueError at the row, because the observation has none."""

    rows = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], select='lorri')
    with pytest.raises(oops.OopsValueError, match="unrecognized select name: 'lorri'"):
        next(rows)


def test_host_instrument_and_kernels(fake_spicedb: FakeSpiceDB) -> None:
    """Each row names the host, the instrument, and the kernels that apply."""

    obs = row_observation()
    assert obs.host == 'New Horizons'
    assert obs.instrument == 'LORRI'
    assert obs.spice_kernels == fake_spicedb.used


def test_kernels_without_cks_for_a_frame_override(fake_spicedb: FakeSpiceDB) -> None:
    """The C kernels are left out if a frame override is given."""

    cmatrix = oops.frame.Cmatrix(oops.Matrix3.IDENTITY)
    (_,) = NewHorizonsLORRI.from_index(INDEX, row_dicts=[ROW], frame=cmatrix)
    assert 'CK' not in fake_spicedb.named('used_basenames')[-1][1]['types']


def test_filter() -> None:
    """filter keeps the rows whose column has the value."""

    rows = observations(filter={'BINNING_MODE': '4x4'})
    assert {obs.dict['BINNING_MODE'] for obs in rows} == {'4x4'}


def test_no_supplement_is_refused() -> None:
    """supplement=None raises HostIndexError, because the index needs its supplement."""

    with pytest.raises(oops.host.HostIndexError, match='needs its supplemental index'):
        NewHorizonsLORRI.from_index(INDEX, supplement=None)


def test_no_supplement_with_rows() -> None:
    """supplement=None is accepted with row_dicts, which are already merged."""

    rows = list(NewHorizonsLORRI.from_index(INDEX, supplement=None, row_dicts=[ROW]))
    assert len(rows) == 1


def test_supplement_in_another_directory(tmp_path: pathlib.Path) -> None:
    """An explicit supplement is read from the directory it names."""

    for suffix in ('.lbl', '.tab'):
        shutil.copy(TEST_FILES / (SUPPLEMENT_NAME + suffix), tmp_path)
    rows = observations(supplement=tmp_path / (SUPPLEMENT_NAME + '.lbl'))
    assert len(rows) == len(index_files())


def test_missing_explicit_supplement(tmp_path: pathlib.Path) -> None:
    """An explicit supplement that does not exist raises FileNotFoundError."""

    with pytest.raises(FileNotFoundError):
        NewHorizonsLORRI.from_index(INDEX, supplement=tmp_path / 'missing.lbl')


def test_supplement_out_of_order(tmp_path: pathlib.Path) -> None:
    """Each index row is paired with the supplement row of the same file, wherever it
    is."""

    for name in ('NHJULO_2001_index_edited', SUPPLEMENT_NAME):
        for suffix in ('.lbl', '.tab'):
            shutil.copy(TEST_FILES / (name + suffix), tmp_path)
    table = tmp_path / (SUPPLEMENT_NAME + '.tab')
    rows = table.read_bytes().split(b'\r\n')[:-1]
    table.write_bytes(b'\r\n'.join([*reversed(rows), b'']))

    shuffled = list(NewHorizonsLORRI.from_index(tmp_path / INDEX.name))
    assert [obs.texp for obs in shuffled] == [obs.texp for obs in observations()]


def test_invalid_fov_type() -> None:
    """An unknown FOV type raises OopsValueError."""

    with pytest.raises(oops.OopsValueError, match="invalid fov_type 'bad'"):
        NewHorizonsLORRI.from_index(INDEX, fov_type='bad')


def test_unknown_keyword() -> None:
    """A keyword that is not listed raises TypeError."""

    with pytest.raises(TypeError, match="unexpected keyword argument 'asof'"):
        NewHorizonsLORRI.from_index(INDEX, asof='2020-01-01')


def test_dispatcher_reads_the_index() -> None:
    """oops.Host.from_index hands a LORRI index to this host."""

    rows = list(oops.Host.from_index(INDEX))
    assert len(rows) == len(index_files())

##########################################################################################

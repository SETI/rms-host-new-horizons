# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

`rms-host-new-horizons` is the New Horizons host plug-in for `oops` (rms-oops). It reads
LORRI images and the Ring-Moon Systems Node metadata indexes through the `oops.Host` /
`oops.host` API. Its siblings are `rms-host-cassini`, `rms-host-galileo` and
`rms-host-voyager`, which read alike.

## Standards

Tooling and conventions follow **rms-polymath**. `.claude/rules/*.md`, which come from it,
are the authoritative coding, testing, documentation, dependency and environment
standards. The repo layout, CI and scripts come from `rms-devenv/repo_template`, adapted as
rms-polymath adapted them, by way of `rms-host-cassini` and `rms-host-galileo`. Model
changes to packaging, CI or scripts on rms-polymath's `pyproject.toml`, `.flake8`,
`.github/workflows/` and `scripts/`, and keep them in step with the sibling hosts. The
rules' references to the two published `.pyi` stubs and `stubtest` apply here to the stubs
described below.

- Hand-aligned columns (assignments, dict colons, `from x     import`) are deliberate. Never
  run `ruff format` or any other auto-formatter.
- Keep the file banners: a line of 90 `#` characters at the top and bottom of each module,
  with a `# host_new_horizons/<file>.py` header (`.pyi` for a stub).

## Current state

- `scripts/run-all-checks.sh` is the single source of truth for the checks: ruff, flake8
  `E12`/`E13`, mypy on `tests/`, pytest, pyroma, stubtest, pip-audit, the Sphinx build
  (`-W -n`), codespell and PyMarkdown. `ruff format` is disabled.
  `.github/workflows/run-tests.yml` runs the same set. `scripts/setup-venv.sh` builds the
  `venv/` that the scripts expect; set `VENV` to use another.
- The type information is published in two stubs: `host_new_horizons/__init__.pyi`
  declares `NewHorizonsLORRI` in full, and `host_new_horizons/oops/__init__.pyi`
  re-exports it. `stubtest` checks them against the runtime in the check script and in CI,
  so adding, renaming or re-signing a public member means updating
  `host_new_horizons/__init__.pyi` in the same change. The `[tool.mypy] exclude`, the
  override list in `pyproject.toml` and `.stubtest-allowlist` keep it off the stub-less
  modules. The two `type: ignore[override]` comments are real mismatches with
  `oops.Host`: `from_file` names its first parameter `fileinfo`, and neither `from_file`
  nor `from_index` takes the `**kwargs` that `oops.Host` declares.
- `docs/conf.py` resolves the short class names in docstrings (`FCPath`, `Observation`,
  ...) through intersphinx with `_SHORT_NAMES`. Add a name there when a nitpicky build
  reports a class from another RMS package.
- Coverage must stay at 100% (`fail_under` in `pyproject.toml`, and the project and patch
  targets in `codecov.yml`). The ubuntu / Python 3.13 CI job uploads
  to Codecov and fails if the upload fails. The upload authenticates through GitHub OIDC
  (`use_oidc`), so it needs no `CODECOV_TOKEN` secret.
- Tests never touch SPICE kernels or spicedb. `tests/oops/conftest.py` replaces them with
  fakes for every test, so new tests get this automatically. Each test also gets its own
  empty file cache under `tmp_path` (the `file_cache` fixture). Synthetic FITS files and
  labels are written with `write_fits()`, `write_label()` and `write_product()` there.
  `test_files/` holds cut-down archive products and a cut-down metadata index with its
  supplement.

## Architecture gotchas

- The oops support lives in the `host_new_horizons.oops` subpackage: `_NewHorizons` in
  `_new_horizons.py` and `NewHorizonsLORRI` in `lorri.py`. `NewHorizonsLORRI` calls
  `_register()` at import time, and `oops/__init__.py` imports it. `Host.from_file()`
  dispatches through the registered hosts' `_detect_in_*` methods, so the host is
  invisible until `host_new_horizons.oops` (or its module) is imported. Nothing loads
  kernels at import.
- `host_new_horizons/__init__.py` imports the hosts lazily, through a PEP 562
  `__getattr__`, so that importing `host_new_horizons` does not import oops. Keep any
  import of `host_new_horizons.oops` out of `host_new_horizons/__init__.py`.
- `_NewHorizons` is never instantiated; all its state lives in class attributes. Its
  `initialize()` defines Arrokoth (NAIF 2486958) with `Body.define_small_body`, whose
  position the spacecraft's SPKs carry (no database row has that SPICE ID), then gives it a
  `NullSurface` of radius zero, because the kernels give no shape and oops would otherwise
  fall back to a 1 km sphere, and furnishes
  every kernel through spicedb at once, for the whole period `START_TIME` to `STOP_TIME`,
  or a metakernel instead. Every kernel comes from the database, by spicedb's own rules:
  `furnish_inst` with its default types (the newest clock kernel, `new_horizons_3381.tsc`
  without `asof`, and every FK and IK), the `NH-SPK-PREDICTED%` SPKs, then the
  `NH-SPK-RECONSTRUCTED%` SPKs so that they win, and every C kernel of -98. The host
  relies on the database's rows for the 2016-2021 C kernels, the reconstructed SPKs of the
  cruise and of the Arrokoth phase, and the predicted SPK `nh_pred_alleph_od164.bsp`,
  which also covers the Sun and the planetary barycenters from 1993 to 2050 and, furnished
  after the planetary SPKs, replaces them for those bodies over that span (target
  directions from the spacecraft are unchanged). `asof` applies to all of them; a kind of
  kernel of which none was released by the date is selected as without a date.
  `NewHorizonsLORRI.initialize()` (keywords `asof` and `meta` only) calls it, builds the
  FOVs, and registers the camera frame `NH_LORRI`, a `Cmatrix` that flips the y and z axes
  of the SPICE frame registered as `NH_LORRI_FLIPPED`. It is idempotent, and `from_file()`
  and `from_index()` call it.
- Every read of a label or a FITS file goes through one function, `_read()`, which
  reads the files (`_read_and_interpret()`), checks them (a FITS file that ends early,
  a primary array that is not one band, an array whose shape is not the label's IMAGE
  LINES and LINE_SAMPLES), extracts every metadata item and header value the
  observation needs, and turns any other failure (KeyError, ValueError, TypeError,
  IndexError, OSError other than FileNotFoundError, astropy's truncation warning) into
  `HostFormatError` naming the file passed. Code that calls SPICE stays outside it, so
  that a cspyce error is never relabeled. `_read()` returns a `_LorriFiles` namedtuple.
- What `from_file()` reads: a FITS input reads the FITS file alone; a label input reads
  the label and the FITS file its `^IMAGE` names, written in the case of the label's own
  name (`_fits_path()`), except that an astrometry read of a label reads the label
  alone. Labels are parsed with the strict method (`_DEFAULT_PDS3_OPTIONS`), which a
  LORRI label passes as written, so the host keeps
  `oops.Host._correct_label_text()` as it is. There is no parser fallback.
- The metadata come from every source read. `_items_from_pds3()` (labels and index
  rows), `_items_from_label()` and `_items_from_header()` give each source's items
  under PDS3 names, leaving out missing values (`_is_missing()`: None,
  `oops.host.is_pds3_null()`, the FITS fill -1e32, and lists or sets of those), and
  `_merge_items()` merges them by `_WINNING_SOURCE`, whose comments cite the evidence
  and the label-differences issue. Never add a rule that looks at the values of one
  image. `dict` is the merged items plus the other keys of each source without missing
  values, where a merged item replaces a key of the same name. It leaves out the FITS
  keywords that `_items_from_header()` converts (`_CONVERTED_KEYWORDS`: SPCSCET,
  EXPTIME, SPCCBTNM, SPCSCLK0, STOPMET, and NAXIS2), whose values it gives only under
  the PDS3 names START_TIME, EXPOSURE_DURATION, TARGET_NAME, and the two clock counts;
  `_dict_items()` drops the LINES of NAXIS2, so a FITS-only read has no line count in
  `dict`. It also leaves out the text-only keywords of `_COMMENTARY_KEYWORDS` (the
  blank keyword, COMMENT, and HISTORY). Code that needs those keywords as the header
  writes them reads `header_dict`. `label_dict` is `Pds3Label.as_dict()` with its times
  as text, `header_dict` is `dict()` of the primary astropy Header, and `headers` is the
  list of astropy Headers. Nothing is reshaped for JSON.
- No value in `dict`, `label_dict` or `header_dict` is a `datetime`. Product labels are
  parsed with `sources=True` (`_PDS3_SOURCES`) and `_new_horizons._label_dict()` gives
  each label time as its exact `_source` text (the same approach as rms-host-cassini's
  `_label_dict`; the `_source` entries are dropped unless the caller's `pds3_options`
  give `sources=True`). `dict`'s START_TIME is the label's text when the header gives
  none, and otherwise the header's SPCSCET - EXPTIME/2 as `julian.iso_from_tai(...,
  digits=6)`, such as "2007-01-08T21:42:01.358741".
- The I/F calibration (`_iof_calibrations()`) is a solar-normalized `FlatCalib` from
  RSOLAR, built outside `_read()` because it needs the target's ephemeris. It is
  omitted without RSOLAR, for a zero exposure, and for a target without a registered
  path (KeyError) or without SP kernel data at mid-exposure (cspyce's OSError). There
  is no spacecraft-distance fallback and no small-body kernel loading.
- No pointing check anywhere: a missing C kernel shows up when the frame is used.
- `from_index()` reads the metadata index and its supplement through
  `oops.Host._index_rows()` with `validate=()`; `MERGE_SUPPLEMENT_BY_FILE` is True, on
  the default key (VOLUME_ID, FILE_SPECIFICATION_NAME). The index value wins where
  both tables give a column. Rows are not repaired or checked: `dict` is the row as the
  tables give it, `_mask` entries included, and `filepath` is the relative
  `VOLUME_ID/FILE_SPECIFICATION_NAME`. BINNING_MODE is looked up without regard to
  case. The supplement is required (`supplement=None` raises `HostIndexError` unless
  `row_dicts` is given). The method returns a generator expression after the call-time
  work, so argument and label errors are raised at the call.
- `select` goes through `oops.Host._apply_select()` on the one-item tuple
  (`_selected()`), which accepts an int, slice, str or tuple of these; None returns the
  observation itself. The host gives its observation no name, so a name raises
  `OopsValueError`.
- Every observation carries the subfields `host` ("New Horizons"), `instrument` ("LORRI")
  and `spice_kernels` (`_NewHorizons.used_kernels()`, which lists the kernels of the
  spacecraft, LORRI, and the bodies of the encounter of the observation's time: the Jupiter
  system before `PLUTO_PHASE_START`, the Pluto system until `ARROKOTH_PHASE_START`, and
  Arrokoth after it. It leaves out the C kernels when
  the pointing does not come from them: a `frame` override, or `pointing` other than
  "spice"), and `exposure_start_sclk`, `exposure_midtime_sclk` and `exposure_end_sclk`,
  set in `_insert_common_subfields()`. Those three come from
  `_NewHorizons.insert_exposure_sclk()`: the text of `cspyce.sce2s(-98, t)` for
  `obs.time[0]`, `obs.midtime` and `obs.time[1]` of the observation as built, so they
  follow a `cadence` or `timeshift` override. A subfield is left out only where `sce2s`
  reports `SPICE(VALUEOUTOFRANGE)` (a time outside the clock's partitions), as
  `ValueError` or `RuntimeError` depending on cspyce's error action. Every other clock
  error propagates, such as a missing clock kernel (`KeyError`, or `RuntimeError` under
  the RUNTIME action). `spacecraft_clock_start_count` and `spacecraft_clock_stop_count`
  stay the label's text. Tests replace sce2s with
  `FakeSclk` in `tests/oops/conftest.py`. The label's clock counts stay as they are.
- Running anything needs SPICE kernels through `spicedb` (`SPICE_PATH`, or
  `$OOPS_RESOURCES/SPICE`, plus `SPICE_SQLITE_DB_NAME`). `spicedb` currently ships inside
  rms-oops.

## Repo etiquette

- Commit subjects are a plain, capitalized, imperative sentence without a type prefix or a
  trailing period. PRs are squash-merged onto `main`.
- Branch names: `<initials>_<YYMMDD>_<topic>`.
- Versions come from `setuptools_scm`; never hand-write a version.

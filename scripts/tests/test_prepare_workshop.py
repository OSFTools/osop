# (C) Crown Copyright, Met Office. All rights reserved.
#
# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Unit tests for scripts/prepare_workshop.py."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
import tarfile
from types import ModuleType

import pytest


@pytest.fixture(scope="module")
def prepare_workshop_module():
    """Load scripts/prepare_workshop.py as a module for testing."""
    script_dir = Path(__file__).resolve().parents[1]
    script_path = script_dir / "prepare_workshop.py"
    sys.path.insert(0, str(script_dir))
    try:
        spec = spec_from_file_location("prepare_workshop", script_path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Unable to load module from {script_path}")
        module = module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(script_dir))
    return module


def _write_file(path: Path, content: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)


def _build_store_test_inputs(root: Path) -> tuple[Path, dict, set[Path]]:
    root.mkdir(parents=True, exist_ok=True)
    config_path = root / "osop_config.yml"
    config_path.write_text("demo: true")

    config = {
        "paths": {
            "base": str(root / "output" / "egypt_demo"),
            "forecast": {
                "downloads": str(
                    root / "output" / "egypt_demo" / "forecast" / "downloads"
                )
            },
            "hindcast": {
                "downloads": str(
                    root / "output" / "egypt_demo" / "hindcast" / "downloads"
                )
            },
        },
        "parameters": {
            "area": "34.22,21.38",
            "pycpt": True,
            "predictor_area": "40.0,-40.359",
        },
        "services": {"ukmo": [604, 1], "dwd": [22, 1], "ecmwf": [51, 1], "mme": [1, 0]},
    }

    files = {
        "output/egypt_demo/forecast/downloads/ukmo_604_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-ukmo",
        "output/egypt_demo/hindcast/downloads/dwd_22_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-dwd",
        "output/egypt_demo/hindcast/downloads/pycpt_ukmo_604_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-ukmo",
        "output/egypt_demo/hindcast/downloads/ukmo_604_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-ukmo",
        "output/egypt_demo/forecast/downloads/pycpt_dwd_22_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-dwd",
        "output/egypt_demo/forecast/downloads/ecmwf_51_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-ecmwf",
        "output/egypt_demo/hindcast/downloads/pycpt_dwd_22_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-dwd",
        "output/egypt_demo/hindcast/downloads/ecmwf_51_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-ecmwf",
        "output/egypt_demo/hindcast/downloads/pycpt_ecmwf_51_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-ecmwf",
        "output/egypt_demo/forecast/downloads/dwd_22_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-dwd",
        "output/egypt_demo/forecast/downloads/pycpt_ecmwf_51_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-ecmwf",
        "output/egypt_demo/forecast/downloads/pycpt_ukmo_604_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-ukmo",
        "output/egypt_demo/hindcast/downloads/era5_total_precipitation_1993-2016_monthly_11_123_34.22.21.38.grib": b"hindcast-era5",
    }

    for relative_path, content in files.items():
        _write_file(root / relative_path, content)

    expected = {config_path, *[root / Path(path) for path in files]}
    return config_path, config, expected


def test_store_workshop_data_finds_expected_files(
    prepare_workshop_module, tmp_path, monkeypatch
):
    """Store_workshop_data should select all expected paths from config-driven patterns."""
    root = tmp_path / "workspace"
    config_path, validated_config, expected_files = _build_store_test_inputs(root)
    tar_path = tmp_path / "inputs.tar"

    fake_run_all = ModuleType("run_all")
    fake_run_all.load_config = lambda _: validated_config
    fake_run_all.validate_config = lambda config: config
    monkeypatch.setitem(sys.modules, "run_all", fake_run_all)

    captured = {}

    def fake_create_tarball(files_to_store, relative_to_dir, tarball_name):
        captured["files"] = set(files_to_store)
        captured["relative_to_dir"] = relative_to_dir
        captured["tarball"] = tarball_name

    monkeypatch.setattr(prepare_workshop_module, "create_tarball", fake_create_tarball)

    prepare_workshop_module.store_workshop_data(tar_path, config_path)

    assert captured["files"] == expected_files
    assert captured["relative_to_dir"] == root
    assert captured["tarball"] == tar_path


def test_store_workshop_data_raises_when_expected_file_missing(
    prepare_workshop_module, tmp_path, monkeypatch
):
    """Store_workshop_data should fail when any expected pattern has no matching file."""
    root = tmp_path / "workspace"
    config_path, validated_config, _ = _build_store_test_inputs(root)
    (
        root
        / "output/egypt_demo/hindcast/downloads/pycpt_ecmwf_51_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib"
    ).unlink()

    fake_run_all = ModuleType("run_all")
    fake_run_all.load_config = lambda _: validated_config
    fake_run_all.validate_config = lambda config: config
    monkeypatch.setitem(sys.modules, "run_all", fake_run_all)

    with pytest.raises(FileNotFoundError, match="Expected exactly one match"):
        prepare_workshop_module.store_workshop_data(
            tmp_path / "inputs.tar", config_path
        )


def test_retrieve_workshop_data_raises_when_target_file_exists(
    prepare_workshop_module, tmp_path
):
    """Retrieval should fail without overwriting existing files."""
    root = tmp_path / "workspace"
    (root / "scripts").mkdir(parents=True)
    existing_file = root / "osop_config.yml"
    existing_file.write_bytes(b"existing")

    tar_path = tmp_path / "inputs.tar"
    source = tmp_path / "source.yml"
    source.write_bytes(b"new")
    with tarfile.open(tar_path, "w") as tar:
        tar.add(source, arcname="osop_config.yml")

    with pytest.raises(FileExistsError, match="already exists"):
        prepare_workshop_module.retrieve_workshop_data(tar_path, root)

    assert existing_file.read_bytes() == b"existing"


def test_retrieve_workshop_data_rejects_member_outside_root(
    prepare_workshop_module, tmp_path
):
    """Retrieval should reject tar members that resolve outside osop_root."""
    root = tmp_path / "workspace"
    root.mkdir(parents=True)

    tar_path = tmp_path / "inputs.tar"
    source = tmp_path / "source.txt"
    source.write_bytes(b"bad")
    with tarfile.open(tar_path, "w") as tar:
        tar.add(source, arcname="../outside.txt")

    with pytest.raises(ValueError, match="outside"):
        prepare_workshop_module.retrieve_workshop_data(tar_path, root)

    assert not (tmp_path / "outside.txt").exists()


def test_retrieve_workshop_data_does_not_partially_extract_on_conflict(
    prepare_workshop_module, tmp_path
):
    """If one member conflicts, retrieval should not extract any files."""
    root = tmp_path / "workspace"
    root.mkdir(parents=True)
    existing_file = root / "osop_config.yml"
    existing_file.write_bytes(b"existing")

    tar_path = tmp_path / "inputs.tar"
    first_source = tmp_path / "first.grib"
    second_source = tmp_path / "second.yml"
    first_source.write_bytes(b"first")
    second_source.write_bytes(b"second")
    with tarfile.open(tar_path, "w") as tar:
        tar.add(
            first_source,
            arcname=(
                "output/egypt_demo/forecast/downloads/"
                "ukmo_604_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib"
            ),
        )
        tar.add(second_source, arcname="osop_config.yml")

    with pytest.raises(FileExistsError, match="already exists"):
        prepare_workshop_module.retrieve_workshop_data(tar_path, root)

    assert existing_file.read_bytes() == b"existing"
    assert not (
        root / "output/egypt_demo/forecast/downloads/"
        "ukmo_604_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib"
    ).exists()


def test_roundtrip_tar_delete_and_retrieve_workshop_files(
    prepare_workshop_module, tmp_path, monkeypatch
):
    """Create tarball from workshop files, delete originals, then restore and compare."""
    root = tmp_path / "workspace"

    files = {
        "osop_config.yml": b"config",
        "output/egypt_demo/forecast/downloads/ukmo_604_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-ukmo",
        "output/egypt_demo/hindcast/downloads/dwd_22_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-dwd",
        "output/egypt_demo/hindcast/downloads/pycpt_ukmo_604_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-ukmo",
        "output/egypt_demo/hindcast/downloads/ukmo_604_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-ukmo",
        "output/egypt_demo/forecast/downloads/pycpt_dwd_22_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-dwd",
        "output/egypt_demo/forecast/downloads/ecmwf_51_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-ecmwf",
        "output/egypt_demo/hindcast/downloads/pycpt_dwd_22_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-dwd",
        "output/egypt_demo/hindcast/downloads/ecmwf_51_1993-2016_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"hindcast-ecmwf",
        "output/egypt_demo/hindcast/downloads/pycpt_ecmwf_51_1993-2016_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"hindcast-pycpt-ecmwf",
        "output/egypt_demo/forecast/downloads/dwd_22_2025-2025_monthly_mean_11_234_34.22.21.38_total_precipitation.grib": b"forecast-dwd",
        "output/egypt_demo/forecast/downloads/pycpt_ecmwf_51_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-ecmwf",
        "output/egypt_demo/forecast/downloads/pycpt_ukmo_604_2025-2025_monthly_mean_11_234_40.0.-40.359_total_precipitation.grib": b"forecast-pycpt-ukmo",
        "output/egypt_demo/hindcast/downloads/era5_total_precipitation_1993-2016_monthly_11_123_34.22.21.38.grib": b"hindcast-era5",
    }

    for relative_path, content in files.items():
        _write_file(root / relative_path, content)

    monkeypatch.chdir(tmp_path)
    tar_base = tmp_path / "temp_osop"
    prepare_workshop_module.create_tarball(
        [root / Path(path) for path in files],
        root,
        tar_base,
    )
    tar_path = tar_base.with_suffix(".tar")
    assert tar_path.exists()

    # Remove original files to simulate a fresh retrieval
    for relative_path in files:
        (root / relative_path).unlink()
        assert not (root / relative_path).exists()

    # Retrieve the workshop data from the tarball into the OSOP root directory
    prepare_workshop_module.retrieve_workshop_data(tar_base, root)

    # Check that all expected files have been restored correctly
    for relative_path, expected_content in files.items():
        assert (root / relative_path).read_bytes() == expected_content

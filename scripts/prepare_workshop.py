"""Store workshop inputs so participants avoid repeated data downloads.

Notes
-----
To avoid many people downloading the same large files at a workshop, this script
can store workshop inputs and retrieve them later.

Expected filepath structure:

osop_config.yml
output/sub_directory/
├── forecast/
│   └── downloads/
├── hindcast/
│   └── downloads/

Storing inputs ahead of the workshop:

1. Setup the OSOP YAML configuration file for the desired workshop scenario.
2. Ensure forecast, hindcast and pycpt are enabled.
3. Set clean_downloads to true so previous downloads are removed before running.
4. Run ``python run_all.py --config <path to yaml config>`` to download data.
5. Run this script with ``--store-inputs`` and the same config path.

You can test success by running this script with ``--retrieve-inputs``.
During the workshop, participants can retrieve pre-stored inputs from local
network or shared storage locations instead of external internet downloads.

Examples
--------
Store inputs after the workflow download step:

>>> cd /path/to/osop
>>> python scripts/prepare_workshop.py --store-inputs /path/to/osop_config.yml --tarball-name /path/to/demo_osop_data.tar

Retrieve inputs during a workshop:

>>> cd /path/to/osop
>>> python scripts/prepare_workshop.py --retrieve-inputs --tarball-name /path/to/demo_osop_data.tar
"""

import argparse
from pathlib import Path
import shutil
import tarfile
from typing import Any


def retrieve_workshop_data(tarball_name: Path, osop_root: Path) -> None:
    """Extract the workshop data from the specified tarball into the appropriate location.

    This script expects this file to be one directory inside the OSOP repository structure.

    Parameters
    ----------
    tarball_name : Path
        The path to the tarball containing the workshop data.
    osop_root : Path
        The root directory of the OSOP repository where the data should be extracted.
    """
    if tarball_name.suffix != ".tar":
        tarball_name = tarball_name.with_suffix(".tar")
    osop_root = osop_root.resolve()

    with tarfile.open(tarball_name, "r") as tar:
        members = [member for member in tar.getmembers() if member.isfile()]
        checked_members: list[tuple[tarfile.TarInfo, Path]] = []

        for member in members:
            member_path = Path(member.name)
            if member_path.is_absolute():
                raise ValueError(
                    f"Stop data retrieval: tar member {member.name} has an absolute path."
                )

            destination_path = (osop_root / member_path).resolve()
            if not destination_path.is_relative_to(osop_root):
                raise ValueError(
                    f"Stop data retrieval: tar member {member.name} is outside {osop_root}."
                )

            if destination_path.exists():
                raise FileExistsError(
                    f"Stop data retrieval: {destination_path} already exists. "
                    "Exiting before extraction."
                )

            checked_members.append((member, destination_path))

        for member, destination_path in checked_members:
            destination_path.parent.mkdir(parents=True, exist_ok=True)
            source_handle = tar.extractfile(member)
            if source_handle is None:
                raise FileNotFoundError(f"Unable to extract tar member {member.name}")
            with source_handle, destination_path.open("wb") as target_handle:
                shutil.copyfileobj(source_handle, target_handle)
                print(f"Created {destination_path}")


def store_workshop_data(tarball_name: Path, config_path: Path) -> None:
    """Store expected workshop data in a tarball for one configuration.

    Parameters
    ----------
    tarball_name : Path
        The path to the tarball where the data will be stored.
    config_path : Path
        The path to the configuration file.
    """
    # Lazy imports, trying to limit potential issues for attendees calling the script in unexpected ways (not sure)
    from run_all import load_config, validate_config

    config = load_config(config_path)
    validated = validate_config(config)

    files_to_store, relative_to_dir = find_expected_files(validated, config_path)
    tarball_name = create_tarball(files_to_store, relative_to_dir, tarball_name)

    print(f"Stored workshop data in tarball: {tarball_name}")


def find_expected_files(
    config: dict[str, Any], config_path: Path
) -> tuple[list[Path], Path]:
    """Use the provided configuration to determine which files are required for storing.

    Parameters
    ----------
    config : dict[str, Any]
        The configuration dictionary containing paths and parameters.
    config_path : Path
        The path to the configuration file.

    Returns
    -------
    tuple[list[Path], Path]
        Absolute paths to the expected files and the directory relative to which
        they should be represented in the archive.

    Raises
    ------
    FileNotFoundError
        If any expected file is not found or if multiple matches are found for a pattern.

    """
    expected_files: set[Path] = set()

    forecast = Path(config["paths"]["forecast"]["downloads"])
    hindcast = Path(config["paths"]["hindcast"]["downloads"])
    relative_to_dir = Path(config["paths"]["base"]).absolute().parents[1]

    # Include the configuration file itself in the expected files.
    if not config_path.absolute().is_relative_to(relative_to_dir):
        raise RuntimeError(
            f"Configuration path {config_path.absolute()} needs to be relative to {relative_to_dir}"
        )
    expected_files.add(config_path.absolute())

    # Add the downloaded forecast and hindcast files to the expected files.
    area_str = ".".join(str(config["parameters"]["area"]).split(","))
    pycpt_enabled = config["parameters"]["pycpt"]
    pycpt_area_str = ".".join(str(config["parameters"]["predictor_area"]).split(","))

    centres = []
    for centre, val in config["services"].items():
        if centre == "mme":
            continue
        if centre.startswith("eccc"):
            centre = "eccc"
        centres.append(f"{centre}_{val[0]}")

    for input_directory in [forecast, hindcast]:
        for centre in centres:
            expected_files.add(
                _match_pattern(input_directory, f"{centre}*{area_str}*.grib")
            )

            if pycpt_enabled:
                expected_files.add(
                    _match_pattern(
                        input_directory, f"pycpt_{centre}*{pycpt_area_str}*.grib"
                    )
                )
    expected_files.add(_match_pattern(hindcast, f"era5*{area_str}*.grib"))

    return sorted(
        (filepath for filepath in expected_files),
        key=lambda path: path.as_posix(),
    ), relative_to_dir


def _match_pattern(input_directory: Path, pattern: str) -> Path:
    """Find the sole absolute path matching the given pattern in the input directory.

    Parameters
    ----------
    input_directory : Path
        The directory to search for the file.
    pattern : str
        The glob pattern to match files against.

    Returns
    -------
    Path
        The absolute path of the matched file.

    Raises
    ------
    FileNotFoundError
        If no file or multiple files match the pattern.
    """
    matched_pattern = [m for m in input_directory.glob(pattern)]
    if len(matched_pattern) != 1:
        raise FileNotFoundError(
            f"Expected exactly one match for {pattern} in {input_directory}, found {len(matched_pattern)}"
        )
    return matched_pattern[0].absolute()


def create_tarball(
    files_to_store: list[Path], relative_to_dir: Path, tarball_name: Path
) -> Path:
    """Create a tarball from the list of files, retaining the parent directory names in the archive.

    Parameters
    ----------
    files_to_store : list[Path]
        Absolute file paths to include in the tarball.
    relative_to_dir : Path
        Directory relative to which archive member names are calculated.
    tarball_name : Path
        Path to the output tarball file. If the suffix is not ".tar", it will be added.

    """
    if tarball_name.suffix != ".tar":
        tarball_name = tarball_name.with_suffix(".tar")

    with tarfile.open(tarball_name, "w", dereference=True) as tar:
        for file_path in files_to_store:
            tar.add(
                file_path, arcname=file_path.relative_to(relative_to_dir).as_posix()
            )

    return tarball_name


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Store or retrieve workshop inputs")

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--store-inputs",
        dest="store_inputs",
        metavar="<path to yaml config>",
        help="For organizers: path to YAML configuration file used to store downloaded inputs",
    )
    group.add_argument(
        "--retrieve-inputs",
        dest="retrieve_inputs",
        action="store_true",
        help="For participants: retrieve stored inputs from the tarball",
    )
    parser.add_argument(
        "--tarball-name",
        type=Path,
        required=True,
        metavar="<path to .tar file>",
        help="File containing or receiving stored input files (.tar)",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()

    if args.store_inputs:
        store_workshop_data(args.tarball_name, Path(args.store_inputs))
    elif args.retrieve_inputs:
        osop_root = Path(__file__).parents[1]
        retrieve_workshop_data(args.tarball_name, osop_root)
    else:
        raise ValueError("Either --store-inputs or --retrieve-inputs must be specified")

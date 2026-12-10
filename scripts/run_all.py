#!/usr/bin/env python3
# (C) Crown Copyright, Met Office. All rights reserved.
#
# This file is part of osop and is released under the BSD 3-Clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Cross-platform top-level runner for OSOP workflows.

This script replaces shell orchestration with a single YAML configuration file.
It preserves the existing step order and subprocess interfaces used by the
legacy shell runner while avoiding shell-specific behavior.
"""

from __future__ import annotations

import argparse
from datetime import datetime
import logging
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import cptcore
import yaml

logger = logging.getLogger(__name__)

ALLOWED_VARIABLES = {"2m_temperature", "total_precipitation"}


class ConfigError(Exception):
    """Raised when the orchestrator configuration is invalid."""


def _parse_bool(value: Any) -> bool:
    """Coerce common boolean config values to ``bool``.

    Accepts booleans, ``0``/``1`` integers, and case-insensitive string values
    such as ``true``/``false``, ``yes``/``no``, and ``on``/``off``.
    """
    if isinstance(value, bool):
        return value

    if isinstance(value, int):
        if value in {0, 1}:
            return bool(value)
        raise ConfigError(f"Invalid boolean value: {value!r}")

    if not isinstance(value, str):
        raise ConfigError(f"Invalid boolean value: {value!r}")

    lowered = value.strip().lower()
    if lowered in {"1", "true", "yes", "y", "on"}:
        return True
    if lowered in {"0", "false", "no", "n", "off"}:
        return False
    raise ConfigError(f"Invalid boolean value: {value!r}")


def parse_leads(leads: str) -> list[int]:
    """Parse comma-separated lead months into positive integers.

    Parameters
    ----------
    leads : str
        Comma-separated lead month values.

    Returns
    -------
    list of int
        Parsed lead month values as positive integers.
    """
    try:
        parsed = [int(item.strip()) for item in leads.split(",") if item.strip()]
    except ValueError as exc:
        raise ConfigError(f"Invalid leads string: {leads}") from exc

    if not parsed or any(val <= 0 for val in parsed):
        raise ConfigError(f"Leads must be positive integers, got: {leads}")
    return parsed


def parse_bbox(bbox: str, name: str) -> list[float]:
    """Parse a bounding-box string into four numeric values.

    Parameters
    ----------
    bbox : str
        Bounding-box string in ``N,W,S,E`` order.
    name : str
        Configuration field name used in validation error messages.

    Returns
    -------
    list of float
        Bounding-box values as ``[north, west, south, east]``.
    """
    parts = [item.strip() for item in bbox.split(",") if item.strip()]
    if len(parts) != 4:
        raise ConfigError(f"{name} must contain 4 comma-separated numbers, got: {bbox}")
    try:
        return [float(item) for item in parts]
    except ValueError as exc:
        raise ConfigError(f"{name} must contain only numbers, got: {bbox}") from exc


def load_config(config_path: Path) -> dict[str, Any]:
    """Load a YAML configuration mapping from disk.

    Parameters
    ----------
    config_path : pathlib.Path
        Path to the YAML configuration file.

    Returns
    -------
    dict of str to Any
        Parsed top-level configuration mapping.
    """
    if not config_path.exists():
        raise ConfigError(f"Config file not found: {config_path}")

    with config_path.open("r", encoding="utf-8") as handle:
        loaded = yaml.safe_load(handle)

    if not isinstance(loaded, dict):
        raise ConfigError("Top-level config must be a YAML mapping")
    return loaded


def _resolve_paths(paths_cfg: dict[str, Any]) -> dict[str, Any]:
    if "base" not in paths_cfg:
        raise ConfigError("paths.base is required")

    base = Path(str(paths_cfg["base"]))
    formatted: dict[str, Any] = {"base": str(base)}

    for key, raw in paths_cfg.items():
        if key == "base":
            continue
        try:
            if isinstance(raw, dict):
                formatted[key] = {
                    inner_key: str(inner_value).format(base=str(base))
                    for inner_key, inner_value in raw.items()
                }
            else:
                formatted[key] = str(raw).format(base=str(base))
        except (KeyError, ValueError) as exc:
            raise ConfigError(f"Invalid placeholder in paths.{key}: {exc}") from exc

    return formatted


def validate_config(config: dict[str, Any]) -> dict[str, Any]:
    """Validate and normalize orchestrator configuration values.

    Raises ``ConfigError`` if any required fields are missing or invalid.

    Parameters
    ----------
    config : dict of str to Any
        Raw configuration mapping.

    Returns
    -------
    dict of str to Any
        Normalized configuration mapping ready for execution.
    """
    required_sections = ["workflow", "parameters", "paths", "centres", "services"]
    for section in required_sections:
        if section not in config:
            raise ConfigError(f"Missing required section: {section}")

    workflow = config["workflow"]
    parameters = config["parameters"]

    try:
        month = int(parameters["month"])
        leads = str(parameters["leads"])
        area = str(parameters["area"])
        variable = str(parameters["variable"])
        pycpt_value = parameters["pycpt"]
    except KeyError as exc:
        raise ConfigError(f"Missing required parameters field: {exc.args[0]}") from exc
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"Invalid parameters value: {exc}") from exc

    if month < 1 or month > 12:
        raise ConfigError(f"Month must be 1-12, got: {month}")

    parse_leads(leads)

    parse_bbox(area, "parameters.area")

    if variable not in ALLOWED_VARIABLES:
        raise ConfigError(
            f"Unsupported variable: {variable}. Allowed: {sorted(ALLOWED_VARIABLES)}"
        )

    pycpt_enabled = _parse_bool(pycpt_value)

    predictor_area = str(parameters.get("predictor_area", ""))
    if pycpt_enabled:
        parse_bbox(predictor_area, "parameters.predictor_area")

    hindcast_enabled = _parse_bool(workflow.get("hindcast", True))
    forecast_enabled = _parse_bool(workflow.get("forecast", False))
    clean_downloads = _parse_bool(workflow.get("clean_downloads", False))
    clean_outputs = _parse_bool(workflow.get("clean_outputs", False))
    if forecast_enabled and "forecast_year" not in parameters:
        raise ConfigError(
            "parameters.forecast_year is required when forecast is enabled"
        )

    centres_cfg = config["centres"]
    if not isinstance(centres_cfg, list) or not centres_cfg:
        raise ConfigError("centres must be a non-empty list")

    if not isinstance(config["services"], dict) or not config["services"]:
        raise ConfigError("services must be a non-empty mapping")

    resolved_paths = _resolve_paths(config["paths"])

    required_top = {"logdir", "hindcast", "forecast"}
    missing_top = required_top - set(resolved_paths)
    if missing_top:
        raise ConfigError(f"Missing required paths entries: {sorted(missing_top)}")

    required_nested = {"downloads", "products", "scores", "plots", "pycpt"}
    for section in ("hindcast", "forecast"):
        if not isinstance(resolved_paths.get(section), dict):
            raise ConfigError(f"paths.{section} must be a mapping")
        missing = required_nested - set(resolved_paths[section])
        if missing:
            raise ConfigError(
                f"Missing required paths.{section} entries: {sorted(missing)}"
            )
    return {
        "workflow": {
            "hindcast": hindcast_enabled,
            "forecast": forecast_enabled,
            "clean_downloads": clean_downloads,
            "clean_outputs": clean_outputs,
        },
        "parameters": {
            "month": month,
            "leads": leads,
            "area": area,
            "variable": variable,
            "location": str(parameters.get("location", "None")),
            "method": (
                None
                if parameters.get("method") in (None, "None", "")
                else str(parameters.get("method"))
            ),
            "pycpt": pycpt_enabled,
            "predictor_area": predictor_area,
            "forecast_year": int(parameters.get("forecast_year", 0)),
        },
        "paths": resolved_paths,
        "centres": config["centres"],
        "services": config["services"],
    }


def write_services_yaml(services: dict[str, Any], destination: Path) -> None:
    """Write the ``parseyml.yml`` file consumed by downstream scripts.

    Parameters
    ----------
    services : dict of str to Any
        Service configuration payload.
    destination : pathlib.Path
        Output location for the YAML file.

    Returns
    -------
    None
        This function writes a file as a side effect.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = {"Services": services}
    with destination.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, sort_keys=False)


def ensure_directories(paths: dict[str, Any]) -> None:
    """Create all configured output directories.

    Parameters
    ----------
    paths : dict of str to Any
        Resolved paths mapping containing workflow output directories.

    Returns
    -------
    None
        This function creates directories as a side effect.
    """
    directory_targets = [
        paths["logdir"],
        paths["hindcast"]["downloads"],
        paths["hindcast"]["products"],
        paths["hindcast"]["scores"],
        paths["hindcast"]["plots"],
        paths["hindcast"]["pycpt"],
        paths["forecast"]["downloads"],
        paths["forecast"]["products"],
        paths["forecast"]["scores"],
        paths["forecast"]["plots"],
        paths["forecast"]["pycpt"],
    ]
    for target in directory_targets:
        Path(target).mkdir(parents=True, exist_ok=True)


def _run_step(command: list[str], env: dict[str, str] | None = None) -> int:
    cmd_display = " ".join(command)
    logger.info("[RUN] %s", cmd_display)
    completed = subprocess.run(command, check=False, env=env)
    return completed.returncode


def _build_subprocess_env(script_dir: Path) -> dict[str, str]:
    """Build environment for subprocesses with repo lib path on PYTHONPATH.

    Parameters
    ----------
    script_dir : pathlib.Path
        Directory containing the orchestration scripts.

    Returns
    -------
    dict of str to str
        Environment mapping for subprocess execution.
    """
    repo_root = script_dir.parent
    lib_path = str((repo_root / "lib").resolve())

    env = os.environ.copy()
    existing = env.get("PYTHONPATH", "")
    if existing:
        env["PYTHONPATH"] = os.pathsep.join([lib_path, existing])
    else:
        env["PYTHONPATH"] = lib_path

    conda_prefix = env.get("CONDA_PREFIX")
    if conda_prefix:
        if sys.platform.startswith("win") or os.name == "nt":
            cpt_bin_dir = Path(conda_prefix) / "Library" / "cpt"
            env["CPT_BIN_DIR"] = str(cpt_bin_dir)
        else:
            cpt_bin_dir = Path(conda_prefix) / "bin"

        existing_path = env.get("PATH", "")
        path_entries = [str(cpt_bin_dir)]
        if existing_path:
            path_entries.append(existing_path)
        env["PATH"] = os.pathsep.join(path_entries)

    return env


def configure_pycpt(subprocess_env: dict[str, str]) -> None:
    """Apply Windows-specific pyCPT configuration.

    Parameters
    ----------
    subprocess_env : dict of str to str
        Environment mapping used by workflow subprocesses.
    """
    if not (sys.platform.startswith("win") or os.name == "nt"):
        return

    try:
        cpt_bin_dir = subprocess_env.get("CPT_BIN_DIR")

        if not cpt_bin_dir:
            return

        cpt_exe = Path(cpt_bin_dir) / "CPT.exe"

        if not cpt_exe.exists():
            raise FileNotFoundError(f"CPT executable not found: {cpt_exe}")

        orig_init = cptcore.CPT.__init__

        def patched_init(self, *args, **kwargs):
            kwargs.setdefault("cpt_executable", str(cpt_exe))
            return orig_init(self, *args, **kwargs)

        cptcore.CPT.__init__ = patched_init
        logger.info("pyCPT Windows only monkeypatch applied in memory")
    except Exception as exc:
        raise RuntimeError("Windows pyCPT monkeypatch failed") from exc


def _build_common_args(config: dict[str, Any], downloaddir: str) -> list[str]:
    params = config["parameters"]
    return [
        "--month",
        str(params["month"]),
        "--leads",
        str(params["leads"]),
        "--area",
        str(params["area"]),
        "--variable",
        str(params["variable"]),
        "--downloaddir",
        downloaddir,
        "--logdir",
        config["paths"]["logdir"],
    ]


def _select_centres(config: dict[str, Any]) -> list[str]:
    selected = config["centres"]
    if not isinstance(selected, list) or not selected:
        raise ConfigError("Selected centres list is empty")
    return [str(item) for item in selected]


def _bool_str(value: bool) -> str:
    return "True" if value else "False"


def _user_confirmation(confirmation_msg="") -> bool:
    """Prompt the user for a yes/no confirmation.

    Parameters
    ----------
    confirmation_msg : str
        Message to display to the user for confirmation.

    Returns
    -------
    bool
        True if the user confirms with 'y', False otherwise.
    """
    if confirmation_msg:
        print(confirmation_msg)
    while True:
        try:
            response = input("Confirm? [y/n]: ").strip().lower()
            if response == "y":
                return True
            elif response == "n" or response == "":
                return False
            else:
                print("Invalid input. Please enter 'y' or 'n'.")
        except (KeyboardInterrupt, EOFError):
            return False


def _clean_files(config: dict[str, Any], auto_yes: bool = False) -> None:
    """Remove all previous output and log directories if they exist.

    Parameters
    ----------
    config : dict of str to Any
        Validated configuration mapping.
    auto_yes : bool, default=False
        If True, automatically confirm deletion without prompting the user.
    """

    def add_directory(raw_path: str) -> None:
        directory = Path(raw_path)
        resolved = directory.resolve()
        if (
            not raw_path.strip()
            or resolved == Path.cwd().resolve()
            or resolved == Path(resolved.anchor)
        ):
            raise ConfigError(f"Unsafe cleanup directory: {raw_path!r}")
        if directory not in directories_to_clean:
            directories_to_clean.append(directory)

    directories_to_clean = []
    enabled = []
    paths = config["paths"]
    active_sections = [
        section
        for section in ("hindcast", "forecast")
        if config["workflow"].get(section, False)
    ]

    # Determine which directories to clean based on workflow configuration
    if config["workflow"]["clean_downloads"]:
        for section in active_sections:
            add_directory(paths[section]["downloads"])
        enabled.append("clean_downloads")

    if config["workflow"]["clean_outputs"]:
        add_directory(paths["logdir"])
        for section in active_sections:
            for key in ("products", "scores", "plots", "pycpt"):
                add_directory(paths[section][key])
        enabled.append("clean_outputs")

    if not enabled:
        return

    confirmation_msg = (
        f"{', '.join(enabled)} enabled. \n"
        "Delete the content of the following directories?\n"
    )
    for directory in directories_to_clean:
        confirmation_msg += f"  {directory}\n"

    if auto_yes or _user_confirmation(confirmation_msg):
        for directory in directories_to_clean:
            if directory.exists():
                shutil.rmtree(directory)
    else:
        print("No files deleted. Continuing")


def run_pipeline(config: dict[str, Any], script_dir: Path) -> None:
    """Execute configured hindcast and forecast workflows.

    Parameters
    ----------
    config : dict of str to Any
        Validated configuration mapping.
    script_dir : pathlib.Path
        Directory containing the workflow scripts to execute.

    Returns
    -------
    None
        This function raises on failures and returns on success.
    """
    paths = config["paths"]
    params = config["parameters"]

    centres = _select_centres(config)
    pycpt_arg = _bool_str(params["pycpt"])
    subprocess_env = _build_subprocess_env(script_dir)
    if params["pycpt"]:
        configure_pycpt(subprocess_env)

    ensure_directories(paths)

    parseyml_path = Path(paths["hindcast"]["downloads"]) / "parseyml.yml"
    write_services_yaml(config["services"], parseyml_path)
    fc_parseyml = Path(paths["forecast"]["downloads"]) / "parseyml.yml"
    shutil.copy2(parseyml_path, fc_parseyml)

    if config["workflow"]["hindcast"]:
        era5_cmd = [
            sys.executable,
            str(script_dir / "get_era5.py"),
            *_build_common_args(config, paths["hindcast"]["downloads"]),
            "--pycpt",
            pycpt_arg,
            "--pycptdir",
            paths["hindcast"]["pycpt"],
        ]
        if _run_step(era5_cmd, env=subprocess_env) != 0:
            raise RuntimeError("ERA5 download failed")
        else:
            print("ERA5 download completed successfully")

        for centre in centres:
            if centre != "mme":
                download_cmd = [
                    sys.executable,
                    str(script_dir / "get_any_hindcast.py"),
                    "--centre",
                    centre,
                    *_build_common_args(config, paths["hindcast"]["downloads"]),
                    "--predictor_area",
                    params["predictor_area"],
                    "--pycpt",
                    pycpt_arg,
                    "--pycptdir",
                    paths["hindcast"]["pycpt"],
                ]
                if _run_step(download_cmd, env=subprocess_env) != 0:
                    raise RuntimeError(f"Hindcast download failed for {centre}")
                else:
                    print(f"Hindcast download for {centre} completed successfully")

            products_cmd = [
                sys.executable,
                str(script_dir / "compute_products.py"),
                "--centre",
                centre,
                *_build_common_args(config, paths["hindcast"]["downloads"]),
                "--productsdir",
                paths["hindcast"]["products"],
                "--predictor_area",
                params["predictor_area"],
                "--pycpt",
                pycpt_arg,
                "--pycptdir",
                paths["hindcast"]["pycpt"],
            ]
            if _run_step(products_cmd, env=subprocess_env) != 0:
                raise RuntimeError(f"Hindcast products computation failed for {centre}")
            else:
                print(
                    f"Hindcast products computation for {centre} completed successfully"
                )

            scores_cmd = [
                sys.executable,
                str(script_dir / "compute_scores.py"),
                "--centre",
                centre,
                *_build_common_args(config, paths["hindcast"]["downloads"]),
                "--scoresdir",
                paths["hindcast"]["scores"],
                "--productsdir",
                paths["hindcast"]["products"],
            ]
            if _run_step(scores_cmd, env=subprocess_env) != 0:
                raise RuntimeError(f"Hindcast scores computation failed for {centre}")
            else:
                print(
                    f"Hindcast scores computation for {centre} completed successfully"
                )

            plots_cmd = [
                sys.executable,
                str(script_dir / "plot_verification.py"),
                "--location",
                params["location"],
                "--centre",
                centre,
                *_build_common_args(config, paths["hindcast"]["downloads"]),
                "--scoresdir",
                paths["hindcast"]["scores"],
                "--plotdir",
                paths["hindcast"]["plots"],
            ]
            if params["method"] is not None:
                plots_cmd.extend(["--method", params["method"]])
            if _run_step(plots_cmd, env=subprocess_env) != 0:
                raise RuntimeError(f"Hindcast plots generation failed for {centre}")
            else:
                print(f"Hindcast plots generation for {centre} completed successfully")

    if config["workflow"]["forecast"]:
        for centre in centres:
            if centre != "mme":
                forecast_download_cmd = [
                    sys.executable,
                    str(script_dir / "get_any_hindcast.py"),
                    "--centre",
                    centre,
                    *_build_common_args(config, paths["forecast"]["downloads"]),
                    "--years",
                    str(params["forecast_year"]),
                    "--predictor_area",
                    params["predictor_area"],
                    "--pycpt",
                    pycpt_arg,
                    "--pycptdir",
                    paths["forecast"]["pycpt"],
                ]
                if _run_step(forecast_download_cmd, env=subprocess_env) != 0:
                    raise RuntimeError(f"Forecast download failed for {centre}")
                else:
                    print(f"Forecast download for {centre} completed successfully")

            forecast_products_cmd = [
                sys.executable,
                str(script_dir / "forecast_products.py"),
                "--centre",
                centre,
                *_build_common_args(config, paths["forecast"]["downloads"]),
                "--downloadhcdir",
                paths["hindcast"]["downloads"],
                "--productshcdir",
                paths["hindcast"]["products"],
                "--productsfcdir",
                paths["forecast"]["products"],
                "--yearsfc",
                str(params["forecast_year"]),
                "--predictor_area",
                params["predictor_area"],
                "--pycpt",
                pycpt_arg,
                "--pycptdir",
                paths["forecast"]["pycpt"],
                "--hindcast_pycptdir",
                paths["hindcast"]["pycpt"],
            ]
            if _run_step(forecast_products_cmd, env=subprocess_env) != 0:
                raise RuntimeError(f"Forecast products computation failed for {centre}")
            else:
                print(
                    f"Forecast products computation for {centre} completed successfully"
                )

            forecast_plots_cmd = [
                sys.executable,
                str(script_dir / "forecast_plots.py"),
                "--location",
                params["location"],
                "--centre",
                centre,
                *_build_common_args(config, paths["forecast"]["downloads"]),
                "--productsfcdir",
                paths["forecast"]["products"],
                "--plotsdir",
                paths["forecast"]["plots"],
                "--yearsfc",
                str(params["forecast_year"]),
            ]
            if _run_step(forecast_plots_cmd, env=subprocess_env) != 0:
                raise RuntimeError(f"Forecast plots generation failed for {centre}")
            else:
                print(f"Forecast plots generation for {centre} completed successfully")

    print("Run completed successfully")


def build_parser() -> argparse.ArgumentParser:
    """Create the command-line argument parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser configured for the orchestration CLI.
    """
    parser = argparse.ArgumentParser(description="Run OSOP workflow from YAML config")
    parser.add_argument(
        "--config",
        default=str(Path(__file__).resolve().parents[1] / "osop_config.yml"),
        help="Path to YAML configuration file",
    )
    parser.add_argument(
        "--yes",
        action="store_true",
        help="Automatically answer yes to prompts",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the orchestration CLI entrypoint.

    Parameters
    ----------
    argv : list of str or None, optional
        Optional argument vector passed to ``argparse``.

    Returns
    -------
    int
        Exit status code returned by validation and pipeline execution.
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    log_file: Path | None = None

    config_path = Path(args.config).expanduser().resolve()
    loaded = load_config(config_path)
    validated = validate_config(loaded)

    _clean_files(validated, auto_yes=args.yes)
    Path(validated["paths"]["logdir"]).mkdir(parents=True, exist_ok=True)

    timestamp_value = datetime.today()
    log_file = (
        Path(validated["paths"]["logdir"])
        / f"run_all_{timestamp_value.strftime('%Y.%m.%d_%H.%M.%S')}.txt"
    )
    logging.basicConfig(
        level=logging.INFO,
        filename=log_file,
        encoding="utf-8",
        filemode="w",
        format="{asctime} - {levelname} - {message}",
        style="{",
        datefmt="%Y.%m.%d %H.%M",
        force=True,
    )
    print(f"Logs will be written to: {log_file.resolve().parent}")

    script_dir = Path(__file__).resolve().parent
    run_pipeline(validated, script_dir)


if __name__ == "__main__":
    main()

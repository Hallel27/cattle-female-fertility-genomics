"""Shared, validated paths for the cattle fertility genomics workflows."""

import os
from pathlib import Path


def _required_directory(variable_name):
    value = os.environ.get(variable_name)

    if not value or not value.strip():
        raise RuntimeError(
            f"{variable_name} is not set. "
            "Set it to the required analysis directory before running this script."
        )

    directory = Path(value).expanduser()

    if not directory.exists():
        raise FileNotFoundError(
            f"{variable_name} points to a directory that does not exist: {directory}"
        )

    if not directory.is_dir():
        raise NotADirectoryError(
            f"{variable_name} must point to a directory, not a file: {directory}"
        )

    return directory.resolve()


def get_phase4_dir():
    """Return the validated Phase 4 analysis directory."""
    return _required_directory("CATTLE_FERTILITY_PROJECT_DIR")


def get_thesis_dir():
    """Return the validated thesis directory."""
    return _required_directory("CATTLE_FERTILITY_THESIS_DIR")

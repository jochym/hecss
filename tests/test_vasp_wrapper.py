"""Unit tests for the remote VASP wrapper's command construction."""

import importlib.util
from importlib.machinery import SourceFileLoader
from pathlib import Path

WRAPPER = Path(__file__).resolve().parents[1] / "example/scripts/hecss-vasp-remote"


def load_wrapper():
    loader = SourceFileLoader("hecss_vasp_remote", str(WRAPPER))
    spec = importlib.util.spec_from_file_location(
        "hecss_vasp_remote", str(WRAPPER), loader=loader
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_direct_run_command_is_shell_safe():
    module = load_wrapper()
    command = module.run_command(
        "cd {workdir} && {vasp} -j {job_name}",
        Path("/scratch/a b"), "job 1", "vasp_std",
    )
    assert command == "cd '/scratch/a b' && vasp_std -j 'job 1'"


def test_extra_inputs_are_copied_into_task_directory(tmp_path):
    module = load_wrapper()
    source = tmp_path / "inputs"
    source.mkdir()
    (source / "KPOINTS").write_text("automatic\n0\ngamma\n4 4 4\n")
    task = tmp_path / "0001"
    task.mkdir()
    assert module.add_extra_inputs(task, source) == ["KPOINTS"]
    assert (task / "KPOINTS").read_text() == (source / "KPOINTS").read_text()

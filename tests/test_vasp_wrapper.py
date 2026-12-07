"""Unit tests for the remote VASP wrapper's command construction."""

import importlib.util
from importlib.machinery import SourceFileLoader
from pathlib import Path

import pytest

WRAPPER = Path(__file__).resolve().parents[1] / "example/scripts/hecss-vasp-remote"


def load_wrapper():
    loader = SourceFileLoader("hecss_vasp_remote", str(WRAPPER))
    spec = importlib.util.spec_from_file_location(
        "hecss_vasp_remote", str(WRAPPER), loader=loader
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_prepared_command_runs_in_the_staged_directory():
    module = load_wrapper()
    command = module.execute_command(
        Path("/scratch/a b"), "/scratch/me/bin/run-vasp", "job1"
    )
    assert command == "cd '/scratch/a b' && /scratch/me/bin/run-vasp"


def test_prepared_command_line_uses_task_name_for_job_name():
    module = load_wrapper()
    command = module.execute_command(
        Path("/scratch/job"),
        "/usr/local/bin/run-vasp6 -J {job_name} -q blade2,blade1 -N 1 -p 64 -- -W",
        "0003",
    )
    assert command == ("cd /scratch/job && /usr/local/bin/run-vasp6 "
                       "-J 0003 -q blade2,blade1 -N 1 -p 64 -- -W")


def test_rsync_is_the_default_transfer(monkeypatch):
    monkeypatch.delenv("HECSS_VASP_REMOTE_TRANSFER", raising=False)
    module = load_wrapper()
    assert module.TRANSFER == "rsync"


def test_rsync_transfer_builds_both_directions(monkeypatch):
    module = load_wrapper()
    module.TRANSFER = "rsync"
    module.HOST = "cluster"
    calls = []
    monkeypatch.setattr(module, "local", lambda args: calls.append(args))

    module.upload(Path("/tmp/INCAR"), "/scratch/me/hecss/job/INCAR")
    module.download(Path("/scratch/me/hecss/job"), Path("/tmp/job"))

    assert calls[0][0] == "rsync"
    assert "-a" in calls[0] and "-e" in calls[0]
    assert calls[0][-1] == "cluster:/scratch/me/hecss/job/INCAR"
    assert calls[1][-2] == "cluster:/scratch/me/hecss/job/"
    assert calls[1][-1] == "/tmp/job/"


def test_extra_inputs_are_copied_into_task_directory(tmp_path):
    module = load_wrapper()
    source = tmp_path / "inputs"
    source.mkdir()
    (source / "KPOINTS").write_text("automatic\n0\ngamma\n4 4 4\n")
    task = tmp_path / "0001"
    task.mkdir()
    assert module.add_extra_inputs(task, source) == ["KPOINTS"]
    assert (task / "KPOINTS").read_text() == (source / "KPOINTS").read_text()


def test_extra_inputs_never_overwrite_ase_inputs(tmp_path):
    module = load_wrapper()
    source = tmp_path / "inputs"
    source.mkdir()
    (source / "POSCAR").write_text("reference structure\n")
    task = tmp_path / "0001"
    task.mkdir()
    (task / "POSCAR").write_text("displaced structure\n")
    with pytest.raises(SystemExit):
        module.add_extra_inputs(task, source)
    assert (task / "POSCAR").read_text() == "displaced structure\n"


def test_complete_result_requires_closed_xml(monkeypatch):
    module = load_wrapper()
    module.HOST = "cluster"
    calls = []

    class Result:
        returncode = 0

    def run(args, **kwargs):
        calls.append(args)
        return Result()

    monkeypatch.setattr(module.subprocess, "run", run)
    assert module.remote_complete(Path("/scratch/me/job/vasprun.xml"))
    assert "</modelspace>" in calls[0][-1]

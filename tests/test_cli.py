"""Smoke tests for the console entry points."""

import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from ase.build import bulk
from ase.io import write
from click.testing import CliRunner

from hecss.cli import (
    calculate_xscale,
    hecss_canonical,
    hecss_sampler,
    plot_bands,
    plot_stats,
    reshape_sample,
    xsl_writer,
)
from hecss.util import write_dfset

COMMANDS = (hecss_sampler, plot_stats, plot_bands, calculate_xscale,
            reshape_sample, hecss_canonical)


@pytest.mark.parametrize("command", COMMANDS, ids=lambda c: c.name)
def test_help(command):
    result = CliRunner().invoke(command, ["--help"])
    assert result.exit_code == 0
    assert command.name in result.output
    assert "Options" in result.output


def test_sampler_cli_disables_dfset_and_progress(monkeypatch, tmp_path):
    from hecss import cli

    captured = {}

    class FakeVasp:
        name = "vasp"

        def __init__(self, **kwargs):
            self.atoms = bulk("Cu")

        def get_potential_energy(self):
            return 0.0

        def set(self, **kwargs):
            pass

    class FakeSampler:
        def __init__(self, cryst, calc, **kwargs):
            captured["pbar"] = kwargs.get("pbar")

        def sample(self, temperature, n, **kwargs):
            captured["sentinel"] = kwargs.get("sentinel")
            return [(0, 0, np.zeros((1, 3)), np.zeros((1, 3)), 0.1)]

        def generate(self, *args, **kwargs):
            return []

    monkeypatch.setattr(cli, "Vasp", FakeVasp)
    monkeypatch.setattr(cli, "HECSS", FakeSampler)
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-n", "--no-pbar", "-e", "0",
         "-S", "recommended", str(structure)],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    assert captured["pbar"] is False
    assert captured["sentinel"] is None


def test_xsl_writer_saves_scale_without_dfset(tmp_path):
    corrections = [np.ones((1, 3))]
    assert xsl_writer(
        None, [], workdir=str(tmp_path), dfset="DFSET.dat",
        scale="scale.dat", xsl=corrections,
    ) is False
    assert (tmp_path / "scale.dat").exists()
    assert not list(tmp_path.glob("*.raw"))


def test_sampler_rejects_zero_temperature(tmp_path):
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    result = CliRunner().invoke(
        hecss_sampler, ["-W", str(tmp_path), "-T", "0", str(structure)]
    )
    assert result.exit_code == 0
    assert "Invalid temperature" in result.output


def test_sampler_quotes_label_in_command(monkeypatch, tmp_path):
    from hecss import cli

    captured = {}

    class FakeVasp:
        name = "vasp"

        def __init__(self, **kwargs):
            self.atoms = bulk("Cu")

        def get_potential_energy(self):
            return 0.0

        def set(self, **kwargs):
            if "command" in kwargs:
                captured["command"] = kwargs["command"]

    class FakeSampler:
        def __init__(self, *args, **kwargs):
            pass

        def sample(self, *args, **kwargs):
            return [(0, 0, np.zeros((1, 3)), np.zeros((1, 3)), 0.1)]

        def generate(self, *args, **kwargs):
            return []

    monkeypatch.setattr(cli, "Vasp", FakeVasp)
    monkeypatch.setattr(cli, "HECSS", FakeSampler)
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    label = "x; echo pwned"
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-e", "0", "-n", "-S", "recommended", "-l", label, str(structure)],
    )
    assert result.exit_code == 0
    assert shlex.split(captured["command"])[-1] == label


def test_arun_uses_exec_not_shell(monkeypatch):
    import asyncio

    from ase.calculators.vasp import Vasp

    from hecss import parallel

    calls = []

    class Proc:
        returncode = 0

        async def communicate(self):
            return (b"", b"")

    async def fake_exec(*args, **kwargs):
        calls.append("exec")
        return Proc()

    async def fake_shell(*args, **kwargs):
        calls.append("shell")
        return Proc()

    monkeypatch.setattr(parallel.asyncio, "create_subprocess_exec", fake_exec)
    monkeypatch.setattr(parallel.asyncio, "create_subprocess_shell", fake_shell)

    assert asyncio.run(Vasp()._arun(command="run-calc label")) == 0
    assert calls == ["exec"]


def test_postprocessing_requires_output(tmp_path):
    sc = bulk("Cu", cubic=True)
    write(tmp_path / "POSCAR", sc)
    np.savetxt(tmp_path / "scale.dat", np.ones((1, len(sc) * 3)))
    result = CliRunner().invoke(
        calculate_xscale,
        [str(tmp_path / "POSCAR"), str(tmp_path / "scale.dat")],
    )
    assert result.exit_code != 0
    assert "Missing option" in result.output

    df = tmp_path / "DFSET.dat"
    for i in range(3):
        write_dfset(df, (i, i, np.zeros((len(sc), 3)), np.zeros((len(sc), 3)), 0.1))
    result = CliRunner().invoke(reshape_sample, [str(df)])
    assert result.exit_code != 0
    assert "Missing option" in result.output


def _fake_sampler_cli(monkeypatch, samples=None):
    from hecss import cli

    samples = [] if samples is None else samples

    class FakeVasp:
        name = "vasp"

        def __init__(self, **kwargs):
            self.atoms = bulk("Cu")

        def get_potential_energy(self):
            return 0.0

        def set(self, **kwargs):
            pass

    class FakeSampler:
        def __init__(self, *args, **kwargs):
            pass

        def sample(self, *args, **kwargs):
            return samples

        def generate(self, *args, **kwargs):
            return samples

    monkeypatch.setattr(cli, "Vasp", FakeVasp)
    monkeypatch.setattr(cli, "HECSS", FakeSampler)
    return cli


@pytest.mark.parametrize("extra_args", ([], ["-e", "3"]))
def test_width_disables_estimation(monkeypatch, tmp_path, extra_args):
    sample = (0, 0, np.zeros((1, 3)), np.zeros((1, 3)), 0.1)
    cli = _fake_sampler_cli(monkeypatch, [sample])
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-n", "-S", "recommended",
         "-w", "1.0", *extra_args, str(structure)],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    assert "Sampling configurations" in result.output
    assert "Conflicting parameters" not in result.output
    assert "Estimating width scale" not in result.output


def test_zero_samples_writes_no_dfset(monkeypatch, tmp_path):
    cli = _fake_sampler_cli(monkeypatch)
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-N", "0", "-w", "1.0", "-e", "0",
         "-S", "recommended", str(structure)],
    )
    assert result.exit_code == 0
    assert "No samples generated" in result.output
    assert not (tmp_path / "DFSET.dat").exists()


def test_dfset_temperature_mismatch_is_only_a_warning(monkeypatch, tmp_path):
    cli = _fake_sampler_cli(monkeypatch)
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    (tmp_path / "DFSET.dat").write_text(
        "## T=300.0\n# set: 0000 config: 0000  energy: 1.000e+00 eV/at\n"
    )
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-T", "600", "-w", "1.0", "-e", "0",
         "-S", "recommended", str(structure)],
    )
    assert result.exit_code == 0
    assert "already contains data for T=300.0 K" in result.output


def test_dfset_header_is_written(monkeypatch, tmp_path):
    sample = (0, 0, np.zeros((1, 3)), np.zeros((1, 3)), 0.1)
    cli = _fake_sampler_cli(monkeypatch, [sample])
    comments = []
    monkeypatch.setattr(
        cli, "write_dfset",
        lambda fn, c, comment="": comments.append(str(comment)),
    )
    structure = tmp_path / "CONTCAR"
    structure.write_text("dummy")
    result = CliRunner().invoke(
        cli.hecss_sampler,
        ["-W", str(tmp_path), "-w", "1.0", "-e", "0",
         "-S", "recommended", str(structure)],
    )
    assert result.exit_code == 0
    assert "T=300.0" in comments


def test_canonical_uses_e0_from_sc_by_default(monkeypatch, tmp_path):
    from hecss import cli

    captured = {}

    class FakeVasp:
        def __init__(self, **kwargs):
            assert kwargs.get("restart") is True
            self.atoms = bulk("Cu")

        def get_potential_energy(self):
            return -123.0

        def set(self, **kwargs):
            pass

    def fake_run(cryst, calculator, temperature, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr(cli, "Vasp", FakeVasp)
    monkeypatch.setattr("hecss.pipeline.run", fake_run)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))
    args = ["-W", str(tmp_path / "WORK"), "-N", "1", str(structure)]

    result = CliRunner().invoke(hecss_canonical, args)
    assert result.exit_code == 0, result.output
    assert captured["energy0"] == -123.0

    result = CliRunner().invoke(hecss_canonical, args + ["--energy0", "-10"])
    assert result.exit_code == 0, result.output
    assert captured["energy0"] == -10.0


def test_canonical_vasp_restarts_from_structure_directory(monkeypatch, tmp_path):
    from hecss import cli

    captured = {}

    class FakeVasp:
        def __init__(self, **kwargs):
            captured["init"] = kwargs
            self.atoms = bulk("Cu")

        def get_potential_energy(self):
            return -10.0

        def set(self, **kwargs):
            captured.setdefault("set", []).append(kwargs)

    def fake_run(cryst, calculator, temperature, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr(cli, "Vasp", FakeVasp)
    monkeypatch.setattr("hecss.pipeline.run", fake_run)
    structure = tmp_path / "sc" / "CONTCAR"
    structure.parent.mkdir()
    write(structure, bulk("Cu"))

    result = CliRunner().invoke(
        hecss_canonical,
        ["-W", str(tmp_path / "calc"), "-N", "1", str(structure)],
    )

    assert result.exit_code == 0, result.output
    assert captured["init"]["restart"] is True
    assert captured["init"]["directory"] == structure.parent
    assert captured["energy0"] == -10.0
    assert {"directory": tmp_path / "calc"} in captured["set"]
    assert {"nsw": 0} in captured["set"]

    # step-0 recompute is optional via --recompute-e0 / -R
    result = CliRunner().invoke(
        hecss_canonical,
        ["-W", str(tmp_path / "calc"), "-N", "1", "-R", str(structure)],
    )
    assert result.exit_code == 0, result.output
    assert captured["energy0"] is None


def test_canonical_help_uses_clear_option_names():
    result = CliRunner().invoke(hecss_canonical, ["--help"])
    assert result.exit_code == 0
    for name in ("--n-eval", "--ensemble-size", "-A", "--max-ablocks"):
        assert name in result.output
    assert "Target total production samples" in result.output


def test_canonical_defaults_to_no_adaptive_blocks(monkeypatch, tmp_path):

    captured = {}

    def fake_run(cryst, calculator, temperature, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.run", fake_run)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))

    result = CliRunner().invoke(
        hecss_canonical, [str(structure), "-C", "EMT", "-N", "1"]
    )
    assert result.exit_code == 0, result.output
    assert captured["max_blocks"] == 0


def test_canonical_cutoff_parses_shells_and_angstrom(monkeypatch, tmp_path):
    captured = []

    def fake_run(cryst, calculator, temperature, **kwargs):
        captured.append(kwargs['cutoff'])
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.run", fake_run)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))
    runner = CliRunner()
    for value in ("3", "2.5"):
        result = runner.invoke(hecss_canonical, [str(structure), "-C", "EMT",
                                                 "--cutoff", value])
        assert result.exit_code == 0, result.output
    assert captured == [3, 2.5]


def test_canonical_resume_keeps_checkpoint_batch_size(monkeypatch, tmp_path):
    captured = {}

    def fake_resume(checkpoint, calculator, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.resume_from_checkpoint", fake_resume)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))
    checkpoint = tmp_path / "old.npz"
    checkpoint.write_bytes(b"")
    workdir = str(tmp_path / "WORK")
    runner = CliRunner()
    result = runner.invoke(hecss_canonical, [str(structure), "-C", "EMT", "-W", workdir,
                                             "--resume", str(checkpoint)])
    assert result.exit_code == 0, result.output
    assert captured["n_eval"] is None
    assert captured["weight_policy"] is None
    assert captured["tau"] is None

    result = runner.invoke(hecss_canonical, [str(structure), "-C", "EMT", "-W", workdir,
                                             "--resume", str(checkpoint), "-N", "5"])
    assert result.exit_code == 0, result.output
    assert captured["n_eval"] == 5


def test_canonical_defaults_weight_policy_and_tau_on_fresh_run(monkeypatch, tmp_path):
    captured = {}

    def fake_run(cryst, calculator, temperature, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.run", fake_run)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))
    result = CliRunner().invoke(
        hecss_canonical, [str(structure), "-C", "EMT", "-W", str(tmp_path / "WORK")])
    assert result.exit_code == 0, result.output
    assert captured["weight_policy"] == "canonical"
    assert captured["tau"] == 1.0


def test_canonical_resume_default_output_follows_the_checkpoint(monkeypatch, tmp_path):
    captured = {}

    def fake_resume(checkpoint, calculator, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.resume_from_checkpoint", fake_resume)
    structure = tmp_path / "CONTCAR"
    write(structure, bulk("Cu"))
    checkpoint = tmp_path / "RUN1.npz"
    checkpoint.write_bytes(b"")
    workdir = str(tmp_path / "WORK")
    runner = CliRunner()
    base = [str(structure), "-C", "EMT", "-W", workdir,
            "--resume", str(checkpoint)]

    result = runner.invoke(hecss_canonical, base)
    assert result.exit_code == 0, result.output
    assert captured["output"] is None

    result = runner.invoke(hecss_canonical, base + ["-d", "CUSTOM.dat"])
    assert result.exit_code == 0, result.output
    assert captured["output"] == str(tmp_path / "WORK" / "CUSTOM.dat")


def test_cli_import_does_not_require_the_kim_runtime():
    """Even a fresh interpreter can import the CLI without kimpy installed."""
    root = Path(__file__).resolve().parents[1]
    code = (
        "import sys\n"
        "class BlockKim:\n"
        "    def find_spec(self, fullname, path=None, target=None):\n"
        "        if fullname == 'ase.calculators.kim' or fullname.startswith('kimpy'):\n"
        "            raise ImportError('KIM runtime deliberately blocked')\n"
        "sys.meta_path.insert(0, BlockKim())\n"
        "import hecss.cli\n"
        "print('imported')\n"
    )
    result = subprocess.run([sys.executable, "-c", code], cwd=root,
                            capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    assert "imported" in result.stdout


def test_canonical_show_params_reads_checkpoint_without_structure(tmp_path):
    checkpoint = tmp_path / 'RUN.npz'
    np.savez_compressed(checkpoint, directory=np.array('/tmp/work'),
                        temperature=np.array(300.0), nwork=np.array(2))
    result = CliRunner().invoke(hecss_canonical, ['--show-params', str(checkpoint)])
    assert result.exit_code == 0, result.output
    assert 'directory: /tmp/work' in result.output
    assert 'temperature: 300.0' in result.output
    assert 'nwork: 2' in result.output


def test_canonical_resume_restores_workdir_from_checkpoint(monkeypatch, tmp_path):
    captured = {}

    def fake_resume(checkpoint, calculator, **kwargs):
        captured.update(kwargs)
        return {"ess": 1.0, "force_residual": 0.0,
                "evaluations": 1, "output": "DFSET.dat"}

    monkeypatch.setattr("hecss.pipeline.resume_from_checkpoint", fake_resume)
    saved = tmp_path / 'saved-work'
    saved.mkdir()
    np.savez_compressed(tmp_path / 'RUN.npz', directory=np.array(str(saved)))
    structure = tmp_path / 'CONTCAR'
    write(structure, bulk("Cu"))
    result = CliRunner().invoke(
        hecss_canonical, [str(structure), '-C', 'EMT',
                          '--resume', str(tmp_path / 'RUN.npz')])
    assert result.exit_code == 0, result.output
    assert captured['directory'] == str(saved)


def test_canonical_refuses_existing_data(monkeypatch, tmp_path):
    from hecss import pipeline

    calls = []

    def fake_evaluate(*args, **kwargs):
        calls.append(1)
        raise AssertionError('calculator must not run')

    monkeypatch.setattr(pipeline, 'evaluate', fake_evaluate)
    structure = tmp_path / 'CONTCAR'
    write(structure, bulk("Cu"))
    workdir = tmp_path / 'WORK'
    workdir.mkdir()
    (workdir / 'DFSET.dat').write_text('expensive data')
    result = CliRunner().invoke(
        hecss_canonical, [str(structure), '-C', 'EMT', '-W', str(workdir)])
    assert result.exit_code != 0
    assert 'Refusing to start' in result.output
    assert calls == []
    assert (workdir / 'DFSET.dat').read_text() == 'expensive data'

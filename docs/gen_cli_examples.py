"""Regenerate the CLI tutorial transcripts, figures and the docs version badge.

Run from the repository root with ``python docs/gen_cli_examples.py``. With
``--check`` the generated files are compared against the committed ones and
nothing in ``docs/`` is modified; this is what CI runs.
"""

import os
import shlex
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")

from click.testing import CliRunner

import hecss
from hecss.cli import (calculate_xscale, hecss_sampler, plot_bands,
                       plot_stats, reshape_sample)

FRAGMENTS = ROOT / "docs" / "_generated" / "cli"
VERSION_JS = FRAGMENTS.parent / "version.js"
FIGURES = ROOT / "docs" / "figures"
WORK = ROOT / "TMP" / "cli"

SC = "example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR"
SCALE = "docs/assets/cli/scale.dat"
DFSET = "example/VASP_3C-SiC_calculated/2x2x2/T_1200K/DFSET.dat"
BANDS = [
    "example/VASP_3C-SiC_calculated/2x2x2/T_300K/phon/cryst.bands",
    "example/VASP_3C-SiC_calculated/2x2x2/T_600K/phon/cryst.bands",
    "example/VASP_3C-SiC_calculated/2x2x2/T_3000K/phon/cryst.bands",
]
FIGURE_NAMES = ("cli-stats.png", "cli-bands.png")

# (fragment name, installed script name, click command, canonical arguments).
CASES = [
    ("sampler_version", "hecss_sampler", hecss_sampler, ["-V"]),
    ("sampler_help", "hecss_sampler", hecss_sampler, ["--help"]),
    ("xscale_help", "calculate_xscale", calculate_xscale, ["--help"]),
    ("xscale_run", "calculate_xscale", calculate_xscale,
     ["-o", "TMP/cli/iscale.dat", "-s", "1", SC, SCALE]),
    ("reshape_help", "reshape_sample", reshape_sample, ["--help"]),
    ("reshape_run", "reshape_sample", reshape_sample,
     ["-o", "TMP/cli/DFSET_1200K.dat", DFSET, "1200"]),
    ("stats_help", "plot_stats", plot_stats, ["--help"]),
    ("stats_plot", "plot_stats", plot_stats,
     ["-n", "-w", "7", "-h", "4", "-o", "docs/figures/cli-stats.png", DFSET, "1200"]),
    ("bands_help", "plot_bands", plot_bands, ["--help"]),
    ("bands_plot", "plot_bands", plot_bands,
     ["-w", "7", "-h", "4", "-l", "300K,600K,3000K",
      "-o", "docs/figures/cli-bands.png", *BANDS]),
]


def render(check):
    """Return the fragments, executing every command with real arguments."""
    fragments = {}
    with tempfile.TemporaryDirectory() as tmp:
        # In --check mode figures go to a scratch directory; the transcript
        # still shows the canonical docs path so the text stays comparable.
        figures = Path(tmp) if check else FIGURES
        for name, script, command, args in CASES:
            run_args = [str(figures / a.rsplit("/", 1)[-1])
                        if a.startswith("docs/figures/") else a for a in args]
            result = CliRunner().invoke(command, run_args)
            if result.exit_code != 0:
                raise RuntimeError(
                    f"{script} {shlex.join(run_args)} failed:\n{result.output}"
                )
            transcript = f"$ {shlex.join([script, *args])}\n\n{result.output}"
            fragments[name] = f"```text\n{transcript.rstrip()}\n```\n"
    return fragments


def main(check=False):
    os.chdir(ROOT)
    WORK.mkdir(parents=True, exist_ok=True)
    fragments = render(check)
    version_js = f'window.HECSS_DOCS_VERSION = "{hecss.__version__}";\n'
    if check:
        stale = [name for name, text in fragments.items()
                 if not (FRAGMENTS / f"{name}.txt").exists()
                 or (FRAGMENTS / f"{name}.txt").read_text() != text]
        if not VERSION_JS.exists() or VERSION_JS.read_text() != version_js:
            stale.append("version.js")
        if stale:
            print(f"Stale generated docs files: {', '.join(stale)}")
            print("Regenerate with: python docs/gen_cli_examples.py")
            return 1
        print(f"CLI examples and docs version ({hecss.__version__}) are up to date.")
        return 0
    FRAGMENTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    for name, text in fragments.items():
        (FRAGMENTS / f"{name}.txt").write_text(text)
    VERSION_JS.write_text(version_js)
    print(f"Written {len(fragments)} CLI transcripts to {FRAGMENTS}")
    print(f"Wrote docs version {hecss.__version__} to {VERSION_JS}")
    print(f"Figures refreshed in {FIGURES}: {', '.join(FIGURE_NAMES)}")
    return 0


if __name__ == "__main__":
    sys.exit(main("--check" in sys.argv[1:]))

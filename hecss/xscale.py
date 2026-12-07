"""Compatibility alias for the normalised virial plot moved to hecss.monitor."""

import warnings

__all__ = ['plot_virial_stat']

from hecss.monitor import plot_virial_stat as _plot_virial_stat


def plot_virial_stat(cryst, smpl, normal=True):
    """Plot normalised virial distributions and return an amplitude matrix.

    Deprecated in 0.7: use ``hecss.monitor.plot_virial_stat`` with
    ``normalised=True`` instead. This alias will be removed in 0.8.
    """
    warnings.warn(
        'hecss.xscale.plot_virial_stat is deprecated; use '
        'hecss.monitor.plot_virial_stat(normalised=True) instead. '
        'This alias will be removed in 0.8.',
        DeprecationWarning,
        stacklevel=2,
    )
    return _plot_virial_stat(cryst, smpl, normal=normal, normalised=True)
